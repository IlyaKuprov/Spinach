% 2D imaging sequence with spiral sampling of the k-space. Syntax:
%
%   mri=spiral(spin_system,parameters,H,R,K,G,F)
%
% This sequence must be called from the imaging() context, which
% would provide H,R,K,G, and F. 
%
% Parameters:
%
%      parameters.t_echo      - delay on each side of the 180-degree
%                               pulse, seconds (TE=2*t_echo)
%
%      parameters.spiral_frq  - angular frequency of the spiral, rad/s
%
%      parameters.spiral_dur  - duration of the spiral, seconds
%
%      parameters.spiral_npts - number of points in the spiral
%                               k-space trajectory
%
%      parameters.grad_amp    - gradient amplitude at the end
%                               of the spiral, T/m
%
% Outputs:
%
%      mri - MRI image with square sinebell apodisation
%
% Prior to being Fourier transformed, the spiral is resampled onto
% a suitable square k-space grid - change the sequence to output
% spiral_kx, spiral_ky and spiral_z variables if you plan to pro-
% cess the data in a different way.
%
% ilya.kuprov@weizmann.ac.il
% a.j.allami@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=spiral.m>

function mri=spiral(spin_system,parameters,H,R,K,G,F)

% Check consistency
grumble(spin_system,parameters,H,R,K,G,F);

% Compose Liouvillian
L=H+F+1i*R+1i*K;

% Make pulse operators
Hp=operator(spin_system,'L+',parameters.spins{1});
Hy=kron(speye(prod(parameters.npts)),(Hp-Hp')/2i);

% Apply 90-degree pulse
rho=step(spin_system,Hy,parameters.rho0,pi/2);

% Evolve for TE/2 before refocusing
rho=evolution(spin_system,L,[],rho,parameters.t_echo,1,'final');

% Apply 180-degree pulse
rho=step(spin_system,Hy,rho,pi);

% Evolve for TE/2 from refocusing to the echo
rho=evolution(spin_system,L,[],rho,parameters.t_echo,1,'final');

% Build the spiral
time_grid=(0:(parameters.spiral_npts-1))*(parameters.spiral_dur/parameters.spiral_npts);
spiral_x=time_grid*(parameters.grad_amp/parameters.spiral_dur).*cos(parameters.spiral_frq*time_grid);
spiral_y=time_grid*(parameters.grad_amp/parameters.spiral_dur).*sin(parameters.spiral_frq*time_grid);

% Get the time step
time_step=(parameters.spiral_dur/parameters.spiral_npts);

% Accumulate the k-space trajectory in cycles per metre
gam=spin(parameters.spins{1});
spiral_kx=(gam/(2*pi))*time_step*[0 cumsum(spiral_x(1:(end-1)))];
spiral_ky=(gam/(2*pi))*time_step*[0 cumsum(spiral_y(1:(end-1)))];

% Report the sampling spiral to the user
kfigure(); plot(spiral_kx,spiral_ky,'b-'); ktitle('$k$-space sampling spiral');
kxlabel('$k_x$, cycles per metre'); kylabel('$k_y$, cycles per metre');
kgrid; axis equal; drawnow();

% Prelocate the spiral trajectory array
spiral_z=zeros([parameters.spiral_npts 1],'like',1i);

% Start feedback timer
feedback=tic();

% Propagate through the spiral
for n=1:parameters.spiral_npts
    
    % Record trajectory point
    spiral_z(n)=parameters.coil'*rho;
    
    % Take a step forward
    rho=step(spin_system,L+spiral_x(n)*G{1}+spiral_y(n)*G{2},rho,time_step);
    
    % Inform the user
    if (n==parameters.spiral_npts)||(toc(feedback)>1)
        report(spin_system,['spiral trajectory step ' num2str(n) '/'...
               num2str(parameters.spiral_npts) '...']);
        feedback=tic();
    end
    
end

% Resample onto square grid
k_max=max(hypot(spiral_kx,spiral_ky));
x_grid=linspace(-k_max,k_max,sqrt(parameters.spiral_npts)/2);
y_grid=linspace(-k_max,k_max,sqrt(parameters.spiral_npts)/2);
[X,Y]=ndgrid(x_grid,y_grid); fid=griddata(spiral_kx,spiral_ky,spiral_z,X,Y,'cubic');

% Replace NaN values with zeros
fid(isnan(fid))=0;

% Apodisation
fid=apodisation(spin_system,fid,{{'sqsin'},{'sqsin'}});

% Fourier transform
mri=fftshift(fft2(ifftshift(fid)));

% Even symmetric grids sample half a bin above the FFT lattice on both axes
npts=size(fid,1);
if mod(npts,2)==0
    phase=exp(-1i*pi*(-npts/2:npts/2-1)/npts);
    mri=phase.'.*mri.*phase;
end

% Retain the in-phase image
mri=real(mri);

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
if (~iscell(G))||(numel(G)<2)
    error('the G argument must be a cell array with at least two gradient operators.');
end
if (~isnumeric(G{1}))||(~isnumeric(G{2}))||...
   (~ismatrix(G{1}))||(~ismatrix(G{2}))
    error('gradient operators must be numeric matrices.');
end
if (~all(size(G{1})==size(H)))||(~all(size(G{2})==size(H)))
    error('gradient operators must have the same dimension as H.');
end
if ~isfield(parameters,'spins')
    error('parameters.spins field must be present.');
end
if (~iscell(parameters.spins))||isempty(parameters.spins)||...
   any(~cellfun(@ischar,parameters.spins(:)))
    error('parameters.spins must be a nonempty cell array of character strings.');
end
if ~isfield(parameters,'npts')
    error('parameters.npts field must be present.');
end
if (~isnumeric(parameters.npts))||(~isreal(parameters.npts))||...
   (~isvector(parameters.npts))||any(~isfinite(parameters.npts))||...
   any(parameters.npts<1)||any(mod(parameters.npts,1)~=0)
    error('parameters.npts must be a vector of finite positive real integers.');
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
if ~isfield(parameters,'t_echo')
    error('specify parameters.t_echo (TE/2, seconds).');
end
if (~isnumeric(parameters.t_echo))||(~isreal(parameters.t_echo))||...
   (~isscalar(parameters.t_echo))||(~isfinite(parameters.t_echo))||(parameters.t_echo<=0)
    error('parameters.t_echo must be a finite positive real scalar.');
end
if ~isfield(parameters,'spiral_frq')
    error('spiral frequency must be specified in parameters.spiral_frq field.');
end
if (~isnumeric(parameters.spiral_frq))||(~isreal(parameters.spiral_frq))||...
   (~isscalar(parameters.spiral_frq))||(~isfinite(parameters.spiral_frq))
    error('parameters.spiral_frq must be a finite real scalar.');
end
if ~isfield(parameters,'spiral_dur')
    error('spiral duration must be specified in parameters.spiral_dur field.');
end
if (~isnumeric(parameters.spiral_dur))||(~isreal(parameters.spiral_dur))||...
   (~isscalar(parameters.spiral_dur))||(~isfinite(parameters.spiral_dur))||...
   (parameters.spiral_dur<=0)
    error('parameters.spiral_dur must be a finite positive real scalar.');
end
if ~isfield(parameters,'grad_amp')
    error('gradient amplitude must be specified in parameters.grad_amp field.');
end
if (~isnumeric(parameters.grad_amp))||(~isreal(parameters.grad_amp))||...
   (~isscalar(parameters.grad_amp))||(~isfinite(parameters.grad_amp))
    error('parameters.grad_amp must be a finite real scalar.');
end
if ~isfield(parameters,'spiral_npts')
    error('number of spiral points must be specified in parameters.spiral_npts field.');
end
if (~isnumeric(parameters.spiral_npts))||(~isreal(parameters.spiral_npts))||...
   (~isscalar(parameters.spiral_npts))||(~isfinite(parameters.spiral_npts))||...
   (parameters.spiral_npts<1)||(mod(parameters.spiral_npts,1)~=0)
    error('parameters.spiral_npts must be a finite positive real integer.');
end
end

% According to a local legend at Oxford's Magdalen College, during the
% the Second World War meat shortages, the College's deer were reclass-
% ified as vegetables to avoid requisition by the Ministry of Food.

