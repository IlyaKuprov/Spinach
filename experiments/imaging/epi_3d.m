% Diffusion weighted 3D echo planar imaging pulse sequence. Syntax: 
% 
%           fid=epi_3d(spin_system,parameters,H,R,K,G,F)
%
% This sequence must be called from the imaging() context, which
% would provide H,R,K,G, and F. Parameters:
%
%  parameters.npts          -  row of three integer voxel counts,
%                              at least two per axis for display and
%                              ten per axis for 'period' or 'fourier'
%
%  parameters.dims          -  row of three positive sample extents
%                              in metres, used for gradient operators
%                              and display
%
%  parameters.image_size    -  number of points in each dimension of
%                              the resulting image
%
%  parameters.ss_grad_amp   -  the amplitude of slice selection
%                              gradient,T/m
%
%  parameters.pe_grad_amp   -  phase encoding gradient amplitude, T/m
%
%  parameters.pe_grad_dur   -  phase encoding gradient duration, s
% 
%  parameters.ro_grad_amp   -  readout gradient amplitude, T/m
%
%  parameters.ro_grad_dur   -  readout gradient duration, s
%
%  parameters.diff_g_amp    -  optional vector of three amplitudes
%                              in T/m along the possibly rotated G
%                              axes, applied during both delays
%
%  parameters.t_echo        -  duration of each delay flanking the
%                              refocusing pulse, seconds
%
% Outputs:
%
%  fid - k-space representation of the image 
% 
% ilya.kuprov@weizmann.ac.il
% ahmed.allami@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=epi_3d.m>

function fid=epi_3d(spin_system,parameters,H,R,K,G,F)

% Check consistency
grumble(spin_system,parameters,H,R,K,G,F);

% Assemble the background
B=H+F+1i*R+1i*K;

% Make pulse operators
Hx=operator(spin_system,'Lx','1H');
Hy=operator(spin_system,'Ly','1H');
Hx=kron(speye(prod(parameters.npts)),Hx);
Hy=kron(speye(prod(parameters.npts)),Hy);

% Apply the slice selection pulse
rho=shaped_pulse_af(spin_system,B+parameters.ss_grad_amp*G{1},...
                    Hx,Hy,parameters.rho0,parameters.rf_frq_list,...
                    parameters.rf_amp_list,parameters.rf_dur_list,...
                    parameters.rf_phi,2,'expv');
                            
% Run the rollback gradient
rho=evolution(spin_system,B-parameters.ss_grad_amp*G{1},...
              [],rho,sum(parameters.rf_dur_list)/2,1,'final');
                      
% Optional diffusion gradient
if isfield(parameters,'diff_g_amp')

    % Evolve for the echo time in the presence of diffusion gradient
    rho=step(spin_system,B+parameters.diff_g_amp(1)*G{1}+...
                           parameters.diff_g_amp(2)*G{2}+...
                           parameters.diff_g_amp(3)*G{3},...
             rho,parameters.t_echo);

else

    % Simply evolve for the echo time
    rho=evolution(spin_system,B,[],rho,parameters.t_echo,1,'final');

end

% Apply an ideal 180-degree pulse
rho=step(spin_system,Hy,rho,pi);

% Optional diffusion gradient
if isfield(parameters,'diff_g_amp')

    % Evolve for the echo time in the presence of diffusion gradient
    rho=step(spin_system,B+parameters.diff_g_amp(1)*G{1}+...
                           parameters.diff_g_amp(2)*G{2}+...
                           parameters.diff_g_amp(3)*G{3},...
             rho,parameters.t_echo);

else

    % Simply evolve for the echo time
    rho=evolution(spin_system,B,[],rho,parameters.t_echo,1,'final');

end
     
% Project out Hx+1i*Hy in every voxel
mri_slice=fpl2phan(rho,coil_state(spin_system,'L+','1H'),parameters.npts);

% Get sample dimension information
dims=zeros(1,6); 
dims([1 3 5])=-parameters.dims/2; 
dims([2 4 6])=+parameters.dims/2;

% Draw the slice in three dimensions
kfigure(); volplot(abs(mri_slice),dims); 
ktitle('after slice sel. and echo'); drawnow();

% Preroll both gradients together for the duration of the shorter prephaser
rho=evolution(spin_system,B-parameters.pe_grad_amp*G{2}...
                           -parameters.ro_grad_amp*G{3},[],rho,...
                            min(parameters.pe_grad_dur,parameters.ro_grad_dur)/2,1,'final');

% Finish the longer prephaser on its own
if parameters.pe_grad_dur>parameters.ro_grad_dur

    % Evolution under the remaining G{2} duration
    rho=evolution(spin_system,B-parameters.pe_grad_amp*G{2},[],rho,...
                 (parameters.pe_grad_dur-parameters.ro_grad_dur)/2,1,'final');

elseif parameters.ro_grad_dur>parameters.pe_grad_dur

    % Evolution under the remaining G{3} duration
    rho=evolution(spin_system,B-parameters.ro_grad_amp*G{3},[],rho,...
                 (parameters.ro_grad_dur-parameters.pe_grad_dur)/2,1,'final');
    
end

% Precompute propagators
P_ro_p=propagator(spin_system,B+parameters.ro_grad_amp*G{3},...
                  parameters.ro_grad_dur/(parameters.image_size(2)-1));
P_ro_m=propagator(spin_system,B-parameters.ro_grad_amp*G{3},...
                  parameters.ro_grad_dur/(parameters.image_size(2)-1));
P_pe_p=propagator(spin_system,B+parameters.pe_grad_amp*G{2},...
                  parameters.pe_grad_dur/(parameters.image_size(1)-1));

% Move to GPU if necessary
if ismember('gpu',spin_system.sys.enable)

    % Upload relevant objects
    rho=gpuArray(rho); P_ro_p=gpuArray(P_ro_p);
    P_ro_m=gpuArray(P_ro_m); P_pe_p=gpuArray(P_pe_p);
    coil=gpuArray(parameters.coil);

    % Preallocate k-space image
    fid=1i*gpuArray.zeros(parameters.image_size);

    % Inform the user
    report(spin_system,'running the EPI loop on GPU...');

else

    % Preallocate k-space image
    fid=zeros(parameters.image_size,'like',1i);

    % Get the coil
    coil=parameters.coil;

    % Inform the user
    report(spin_system,'running the EPI loop on CPU...');

end

% Phase encoding loop
for n=1:parameters.image_size(1)

    % Inform the user
    report(spin_system,['phase encoding rung ' int2str(n) ...
                        '/' int2str(parameters.image_size(1))]);
    
    % Determine readout gradient sign
    ro_grad_sign=2*mod(n,2)-1;
    
    % Readout loop
    for k=1:parameters.image_size(2)
        
        % Propagate only between samples, not across a turn
        if ro_grad_sign>0
            fid(n,k)=hdot(coil,rho);
            if k<parameters.image_size(2)
                rho=P_ro_p*rho;
            end
        else
            if k>1
                rho=P_ro_m*rho;
            end
            fid(n,parameters.image_size(2)-k+1)=hdot(coil,rho);
        end
        
    end
    
    % Propagate under encoding gradient
    rho=P_pe_p*rho;
    
end

% Retrieve the fid
fid=gather(fid);

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K,G,F)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('this function is only available in sphten-liouv and zeeman-liouv formalisms.');
end
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||...
   (~isnumeric(F))||(~ismatrix(H))||(~ismatrix(R))||...
   (~ismatrix(K))||(~ismatrix(F))
    error('H,R,K,F arguments must be matrices.');
end
if (~all(size(H)==size(R)))||...
   (~all(size(R)==size(K)))||...
   (~all(size(K)==size(F)))
    error('H,R,K,F matrices must have the same dimension.');
end
if (~iscell(G))||(numel(G)<3)
    error('the G argument must be a cell array with at least three gradient operators.');
end
if (~isnumeric(G{1}))||(~isnumeric(G{2}))||(~isnumeric(G{3}))||...
   (~ismatrix(G{1}))||(~ismatrix(G{2}))||(~ismatrix(G{3}))
    error('gradient operators must be numeric matrices.');
end
if (~all(size(G{1})==size(H)))||...
   (~all(size(G{2})==size(H)))||...
   (~all(size(G{3})==size(H)))
    error('gradient operators must have the same dimension as H.');
end
if ~isfield(parameters,'rho0')
    error('parameters.rho0 field must be present.');
end
if (~isnumeric(parameters.rho0))||(~iscolumn(parameters.rho0))||...
   (size(parameters.rho0,1)~=size(H,1))
    error('parameters.rho0 must be a state vector of the same dimension as H.');
end
if ~isfield(parameters,'coil')
    error('parameters.coil field must be present.');
end
if (~isnumeric(parameters.coil))||(~iscolumn(parameters.coil))||...
   (size(parameters.coil,1)~=size(H,1))
    error('parameters.coil must be a state vector of the same dimension as H.');
end
if ~isfield(parameters,'npts')
    error('parameters.npts field must be present.');
end
if (~isnumeric(parameters.npts))||(~isreal(parameters.npts))||...
   (~isvector(parameters.npts))||(numel(parameters.npts)~=3)||...
   any(~isfinite(parameters.npts))||any(parameters.npts<1)||...
   any(mod(parameters.npts,1)~=0)
    error('parameters.npts must be a vector of three finite positive real integers.');
end
if ~isfield(parameters,'dims')
    error('parameters.dims field must be present.');
end
if (~isnumeric(parameters.dims))||(~isreal(parameters.dims))||...
   (~isvector(parameters.dims))||(numel(parameters.dims)~=3)||...
   any(~isfinite(parameters.dims))||any(parameters.dims<=0)
    error('parameters.dims must be a vector with three finite positive real numbers.');
end
if ~isfield(parameters,'image_size')
    error('parameters.image_size field must be present.');
end
if (~isnumeric(parameters.image_size))||(~isreal(parameters.image_size))||...
   (~isvector(parameters.image_size))||(numel(parameters.image_size)~=2)||...
   any(~isfinite(parameters.image_size))||any(parameters.image_size<2)||...
   any(mod(parameters.image_size,1)~=0)
    error('parameters.image_size must be a vector of two finite real integers greater than one.');
end
if ~isfield(parameters,'rf_frq_list')
    error('parameters.rf_frq_list field must be present.');
end
if (~isnumeric(parameters.rf_frq_list))||(~isreal(parameters.rf_frq_list))||...
   (~isvector(parameters.rf_frq_list))||any(~isfinite(parameters.rf_frq_list))
    error('parameters.rf_frq_list must be a finite real vector.');
end
if ~isfield(parameters,'rf_amp_list')
    error('parameters.rf_amp_list field must be present.');
end
if (~isnumeric(parameters.rf_amp_list))||(~isreal(parameters.rf_amp_list))||...
   (~isvector(parameters.rf_amp_list))||any(~isfinite(parameters.rf_amp_list))
    error('parameters.rf_amp_list must be a finite real vector.');
end
if ~isfield(parameters,'rf_dur_list')
    error('parameters.rf_dur_list field must be present.');
end
if (~isnumeric(parameters.rf_dur_list))||(~isreal(parameters.rf_dur_list))||...
   (~isvector(parameters.rf_dur_list))||any(~isfinite(parameters.rf_dur_list))||...
   any(parameters.rf_dur_list<=0)
    error('parameters.rf_dur_list must be a finite positive real vector.');
end
if ~isfield(parameters,'rf_phi')
    error('parameters.rf_phi field must be present.');
end
if (~isnumeric(parameters.rf_phi))||(~isreal(parameters.rf_phi))||...
   (~isscalar(parameters.rf_phi))||(~isfinite(parameters.rf_phi))
    error('parameters.rf_phi must be a finite real scalar.');
end
if (numel(parameters.rf_frq_list)~=numel(parameters.rf_amp_list))||...
   (numel(parameters.rf_amp_list)~=numel(parameters.rf_dur_list))
    error('parameters.rf_frq_list, parameters.rf_amp_list, and parameters.rf_dur_list must have the same number of elements.');
end
if ~isfield(parameters,'t_echo')
    error('echo time must be specified in parameters.t_echo field.');
end
if (~isnumeric(parameters.t_echo))||(~isreal(parameters.t_echo))||...
   (~isscalar(parameters.t_echo))||(~isfinite(parameters.t_echo))||(parameters.t_echo<=0)
    error('parameters.t_echo must be a finite positive real scalar.');
end
if ~isfield(parameters,'ro_grad_dur')
    error('the frequency encoding gradient duration must be specified in parameters.ro_grad_dur field.');
end
if (~isnumeric(parameters.ro_grad_dur))||(~isreal(parameters.ro_grad_dur))||...
   (~isscalar(parameters.ro_grad_dur))||(~isfinite(parameters.ro_grad_dur))||...
   (parameters.ro_grad_dur<=0)
    error('parameters.ro_grad_dur must be a finite positive real scalar.');
end
if ~isfield(parameters,'pe_grad_dur')
    error('the phase encoding gradient duration must be specified in parameters.pe_grad_dur field.');
end
if (~isnumeric(parameters.pe_grad_dur))||(~isreal(parameters.pe_grad_dur))||...
   (~isscalar(parameters.pe_grad_dur))||(~isfinite(parameters.pe_grad_dur))||...
   (parameters.pe_grad_dur<=0)
    error('parameters.pe_grad_dur must be a finite positive real scalar.');
end
if ~isfield(parameters,'ro_grad_amp')
    error('readout gradient amplitude must be specified in parameters.ro_grad_amp field.');
end
if (~isnumeric(parameters.ro_grad_amp))||(~isreal(parameters.ro_grad_amp))||...
   (~isscalar(parameters.ro_grad_amp))||(~isfinite(parameters.ro_grad_amp))
    error('parameters.ro_grad_amp must be a finite real scalar.');
end
if ~isfield(parameters,'pe_grad_amp')
    error('phase encoding gradient amplitude must be specified in parameters.pe_grad_amp field.');
end
if (~isnumeric(parameters.pe_grad_amp))||(~isreal(parameters.pe_grad_amp))||...
   (~isscalar(parameters.pe_grad_amp))||(~isfinite(parameters.pe_grad_amp))
    error('parameters.pe_grad_amp must be a finite real scalar.');
end
if ~isfield(parameters,'ss_grad_amp')
    error('slice selection gradient amplitude must be specified in parameters.ss_grad_amp field.');
end
if (~isnumeric(parameters.ss_grad_amp))||(~isreal(parameters.ss_grad_amp))||...
   (~isscalar(parameters.ss_grad_amp))||(~isfinite(parameters.ss_grad_amp))
    error('parameters.ss_grad_amp must be a finite real scalar.');
end
if isfield(parameters,'diff_g_amp')&&((~isnumeric(parameters.diff_g_amp))||...
   (~isreal(parameters.diff_g_amp))||(~isvector(parameters.diff_g_amp))||...
   (numel(parameters.diff_g_amp)~=3)||any(~isfinite(parameters.diff_g_amp)))
    error('parameters.diff_g_amp must be a vector with three finite real numbers.');
end
end

% The problem with Australians is not that so many of them 
% are descended from convicts, but that so many are descen-
% ded from prison officers.
%
% Clive James

