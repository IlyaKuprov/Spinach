% Evaluates the squared modulus of the normalised trace overlap with a
% target unitary. Syntax:
%
%   [traj,fidelity,grad]=grape_gate(spin_system,drifts,ops,wave,target)
%
% Parameters:
%
%   spin_system - Spinach system prepared by optimcon for gate control
%
%   drifts      - cell array with one drift Hamiltonian or one per time
%                 slice, each of the same size as the target
%
%   ops         - cell array of Hilbert-space control operators, one
%                 per row of wave and of the same size as the target
%
%   wave        - [ncontrols x nsteps] rectangle waveform, rad/s
%
%   target      - Hilbert-space unitary to be implemented
%
% Outputs:
%
%   traj        - structure with an empty forward trajectory
%
%   fidelity    - squared modulus of the trace overlap normalised by
%                 the Hilbert dimension squared
%
%   grad        - real derivative with respect to each sample in wave,
%                 of the same size as wave
%
% Note: slice histories are retained only when the gradient is requested.
%
% Talos <talos@spindynamics.org>

function [traj,fidelity,grad]=grape_gate(spin_system,drifts,ops,wave,target)

% Check consistency
grumble(spin_system,drifts,ops,wave,target);

% Read the time grid and initialise the running time-ordered product
nsteps=size(wave,2);
dim=size(target,1);
U=eye(dim);
dt=spin_system.control.pulse_dt;

% Check whether the gradient was requested
need_grad=nargout>2;

% Retain slice histories only for the backward derivative sweep
if need_grad
    prefix=cell(1,nsteps);
    H=cell(1,nsteps);
    P=cell(1,nsteps);
end

% Accumulate the pulse in chronological order
for n=1:nsteps

    % Assemble the physical slice Hamiltonian
    Hslice=drifts{min(n,numel(drifts))};
    for k=1:numel(ops)
        Hslice=Hslice+wave(k,n)*ops{k};
    end

    % Exponentiate -1i*dt(n)*Hslice to obtain the slice propagator
    Pslice=propagator(spin_system,Hslice,dt(n));

    % Save the preceding product and both slice matrices for differentiation
    if need_grad
        prefix{n}=U;
        H{n}=Hslice;
        P{n}=Pslice;
    end

    % Apply the slice propagator on the left
    U=Pslice*U;

end

% Squared modulus of the normalised trace overlap
overlap=trace(target'*U)/dim;
fidelity=abs(overlap)^2;

% Return an empty forward trajectory
traj=struct('forward',[]);

% Differentiate the overlap using a backward suffix sweep
if need_grad

    % Initialise the left trace factor with the adjoint of the target
    suffix=target';

    % Preallocate the waveform gradient
    grad=zeros(size(wave));

    % Traverse the slices in reverse chronological order
    for n=nsteps:-1:1

        % Contract each slice derivative with the same full overlap
        for k=1:numel(ops)
            D=dirdiff(spin_system,H{n},ops{k},dt(n),2);
            grad(k,n)=2*real(conj(overlap)*trace(suffix*D{2}*prefix{n}))/dim;
        end

        % Include this propagator in the suffix for the preceding slice
        suffix=suffix*P{n};

    end

end

end

% Consistency enforcement
function grumble(spin_system,drifts,ops,wave,target)
if ~strcmp(spin_system.bas.formalism,'zeeman-hilb')||...
   ~strcmp(spin_system.control.integrator,'rectangle')
    error('gate evaluation requires rectangle Hilbert-space propagation.');
end
if ~isnumeric(wave)||~isreal(wave)||~ismatrix(wave)||...
   size(wave,1)~=numel(ops)||size(wave,2)~=numel(spin_system.control.pulse_dt)
    error('gate waveform dimensions must match the operators and time slices.');
end
if ~iscell(drifts)||~ismember(numel(drifts),[1 size(wave,2)])||...
   ~iscell(ops)||~isnumeric(target)||size(target,1)~=size(target,2)
    error('gate drift, controls, or target dimensions are invalid.');
end
end


