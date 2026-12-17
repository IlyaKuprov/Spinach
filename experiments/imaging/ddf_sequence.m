% Piecewise-constant imaging sequence with a self-consistent secular
% distant dipolar field in separated rotating frames. Syntax:
%
%                 fid=imaging(spin_system,@ddf_sequence,parameters)
%
% Parameters: in addition to ordinary numeric 3D imaging inputs
%
%   needs      - {'ddf'} for feedback, {} for the linear control
%   frames, rho_ref, field - imaging inputs to ddf_hamiltonian()
%   duration   - S-by-1 segment durations (s); zero allows initial read
%   gradient   - S-by-3 Cartesian gradients (T/m) on voxel centres
%   rf         - one column per spin of nutation frequencies (rad/s), real X, imag Y
%   steps      - S-by-1 positive integer substep counts
%   acquire    - S-by-1 logical enabling detection at segment ends
%
% Outputs:
%
%   fid        - complex column of raw coil'*rho samples in time order
%
% Longitudinal fields act on all targets with their signed gyromagnetic
% ratios. Transverse fields act only within the source rotating frame.
% Controls, transport, and feedback act simultaneously during each
% finite segment; split the waveform wherever any control changes.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=ddf_sequence.m>

function fid=ddf_sequence(spin_system,parameters,H,R,K,G,F)

% Check consistency
grumble(spin_system,parameters,H,R,K,G,F);

% RF controls on each spin site in its working frame
nspins=spin_system.comp.nspins;
rf_ops=cell(nspins,2);
for q=1:nspins
    rf_ops{q,1}=operator(spin_system,'Lx',q);
    rf_ops{q,2}=operator(spin_system,'Ly',q);
end

% Convert endpoint-to-endpoint context ramps into cell-centred ramps
for a=1:3
    G{a}=G{a}*((parameters.npts(a)-1)/parameters.npts(a));
end

% Assemble the common drift and initialise the receiver
fixed=F+1i*R+1i*K;
if ~isa(H,'function_handle')
    fixed=fixed+H;
end
rho=parameters.rho0;
fid=zeros(nnz(parameters.acquire),1);
sample=0;
time=0;

% Hold the external controls constant between waveform edges
for n=1:numel(parameters.duration)

    % Combine site-selective RF and three simultaneous gradient axes
    segment=fixed;
    for a=1:3
        segment=segment+parameters.gradient(n,a)*G{a};
    end
    for q=1:nspins
        pulse=real(parameters.rf(n,q))*rf_ops{q,1}+imag(parameters.rf(n,q))*rf_ops{q,2};
        segment=segment+kron(speye(parameters.spc_dim),pulse);
    end

    % Evaluate the field at the internal stages of each nonlinear step
    if parameters.duration(n)>0

        % Choose the propagator for this finite interval
        if isa(H,'function_handle')

            % Recompute the nonlinear generator at each LG4 stage
            generator=@(t,stage)segment+H(t,stage);
            dt=parameters.duration(n)/parameters.steps(n);
            for k=1:parameters.steps(n)
                rho=step(spin_system,{generator,time+(k-1)*dt,'LG4'},rho,dt);
            end

        else

            % Propagate the constant linear generator in one step
            rho=step(spin_system,segment,rho,parameters.duration(n));

        end

    end
    time=time+parameters.duration(n);

    % Sample only the declared receiver without changing its phase
    if parameters.acquire(n)
        sample=sample+1;
        fid(sample)=parameters.coil'*rho;
    end

end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K,G,F)
if ~isfield(parameters,'needs')||~(isequal(parameters.needs,{})||isequal(parameters.needs,{'ddf'}))
    error('request dipolar feedback with parameters.needs={''ddf''}, or specify {} for a linear control.');
end
if isa(H,'function_handle')~=isequal(parameters.needs,{'ddf'})
    error('the requested field and the imaging Hamiltonian do not match.');
end
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('a Liouville-space basis is required.');
end
if ~(isa(H,'function_handle')||isa(H,'double')||isa(H,'single'))||...
   ~all(cellfun(@(op)isa(op,'double')||isa(op,'single'),[{R,K,F} G]))
    error('numeric imaging generators are required.');
end
if (~isnumeric(parameters.npts))||(~isequal(size(parameters.npts),[1 3]))||...
   (~isreal(parameters.npts))||(any(~isfinite(parameters.npts(:))))||...
   (any(parameters.npts(:)~=fix(parameters.npts(:))))||(any(parameters.npts(:)<=0))
    error('parameters.npts must be a 1-by-3 row of positive integers.');
end
if isfield(parameters,'grad_angles')
    error('provide the gradient components in unrotated laboratory axes.');
end
dim=spin_system.bas.offsets(end)*prod(parameters.npts);
if ~isfloat(parameters.rho0)||~isequal(size(parameters.rho0),[dim 1])||any(~isfinite(parameters.rho0))
    error('rho0 must be a finite column on the spin-space grid.');
end
if ~isfloat(parameters.coil)||~isequal(size(parameters.coil),[dim 1])||any(~isfinite(parameters.coil))
    error('coil must be a finite column on the spin-space grid.');
end
if (~isfloat(parameters.duration))||(~iscolumn(parameters.duration))||...
   (isempty(parameters.duration))||(~isreal(parameters.duration))||...
   (any(~isfinite(parameters.duration(:))))||(any(parameters.duration(:)<0))
    error('parameters.duration must be a non-empty real finite nonnegative floating-point column.');
end
count=numel(parameters.duration);
if (~isfloat(parameters.rf))||(~isequal(size(parameters.rf),[count spin_system.comp.nspins]))||...
   (any(~isfinite(parameters.rf(:))))
    error('parameters.rf must be a finite RF array with one row per segment and one column per spin.');
end
if (~isfloat(parameters.gradient))||(~isequal(size(parameters.gradient),[count 3]))||...
   (~isreal(parameters.gradient))||(any(~isfinite(parameters.gradient(:))))
    error('parameters.gradient must be a finite real array of three gradient components per segment.');
end
if (~isnumeric(parameters.steps))||(~isequal(size(parameters.steps),[count 1]))||...
   (~isreal(parameters.steps))||(any(~isfinite(parameters.steps(:))))||...
   (any(parameters.steps(:)~=fix(parameters.steps(:))))||(any(parameters.steps(:)<=0))
    error('parameters.steps must be a column of positive substep counts, one per waveform segment.');
end
if (~islogical(parameters.acquire))||(~isequal(size(parameters.acquire),[count 1]))
    error('parameters.acquire must be a logical column with one entry per segment.');
end
end

