% Piecewise-constant imaging sequence with a self-consistent secular
% distant dipolar field in separated rotating frames. Syntax:
%
%                 fid=imaging(spin_system,@ddf_sequence,parameters)
%
% Parameters (in addition to ordinary numeric 3D imaging inputs):
%
%   groups     - 1-by-Q cell of site-index rows partitioning the spins;
%                each group must contain only one isotope
%   frames     - 1-by-Q integer labels; groups in a common rotating
%                frame share transverse fields and must be one isotope
%   magnetisation - signed equilibrium magnetisation per group (1-by-Q,
%                A/m); zero makes that group a passive target
%   rho_ref    - local equilibrium spin-state column for this calibration
%   field      - linear field handle mapping N-by-3 real magnetisation
%                densities (A/m) to N-by-3 real secular fields (T),
%                with voxels in MATLAB [X Y Z] linear order
%   duration   - S-by-1 segment durations (s); zero allows initial read
%   gradient   - S-by-3 Cartesian gradients (T/m) on voxel centres
%   rf         - S-by-Q nutation frequencies (rad/s), real X, imag Y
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

function fid=ddf_sequence(spin_system,parameters,H,R,K,G,F)

% Check consistency
grumble(spin_system,parameters,H,R,K,G,F);

% Prepare the dipolar feedback and group-selective RF commutators
[feedback,ops]=ddf_hamiltonian(spin_system,parameters);

% Convert endpoint-to-endpoint context ramps into cell-centred ramps
for a=1:3

    G{a}=G{a}*((parameters.npts(a)-1)/parameters.npts(a));

end

% Assemble the common drift and initialise the receiver
fixed=H+F+1i*R+1i*K;
rho=parameters.rho0;
fid=zeros(nnz(parameters.acquire),1);
sample=0;
time=0;

% Hold the external controls constant between waveform edges
for n=1:numel(parameters.duration)

    % Combine group-selective RF and three simultaneous gradient axes
    segment=fixed;
    for a=1:3

        segment=segment+parameters.gradient(n,a)*G{a};

    end
    for q=1:numel(parameters.groups)

        pulse=real(parameters.rf(n,q))*ops{q,1}+imag(parameters.rf(n,q))*ops{q,2};
        segment=segment+kron(speye(parameters.spc_dim),pulse);

    end

    % Evaluate the field at the internal stages of each nonlinear step
    if parameters.duration(n)>0

        if any(parameters.magnetisation)

            generator=@(~,stage)segment+feedback(stage);
            dt=parameters.duration(n)/parameters.steps(n);
            for k=1:parameters.steps(n)

                rho=step(spin_system,{generator,time+(k-1)*dt,'LG4'},rho,dt);

            end
        else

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
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('a Liouville-space basis is required.');
end
if ~all(cellfun(@(op)isa(op,'double')||isa(op,'single'),[{H,R,K,F} G]))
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
if (~isfloat(parameters.rf))||(~isequal(size(parameters.rf),[count numel(parameters.groups)]))||...
   (any(~isfinite(parameters.rf(:))))
    error('parameters.rf must be a finite RF array with one row per segment and one column per group.');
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


