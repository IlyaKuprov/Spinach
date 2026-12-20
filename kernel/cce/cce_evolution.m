% Propagate a retained cluster using conventional or projected branch generators.
% Syntax:
%
%   [answer,state_error]=cce_evolution(spin_system,L,coil,rho,timestep,...
%                                      nsteps,output)
%
% Parameters:
%
%   spin_system - retained subsystem returned by cce_subsystem
%
%   L           - conventional angular-frequency generator H+1i*R+1i*K or
%                 projected cell {left,right,dissipator}
%
%   coil        - detector matrix, vector, or cell of detectors
%
%   rho         - initial square Hilbert matrix or column-major state vector;
%                 projected states are bath-coherence vectors
%
%   timestep    - finite time step in seconds
%
%   nsteps      - nonnegative integer number of intervals
%
%   output      - 'final' for the last state, 'trajectory' for all states,
%                 'observable' for Hilbert-Schmidt detection, or 'total' for
%                 the sum of trajectory states
%
% Outputs:
%
%   answer      - state after nsteps intervals, trajectory in columns
%                 (Liouville or projected) or pages (Hilbert), one column per
%                 detector, or summed state. Trajectories, observables, and
%                 sums include t=0
%
%   state_error - optional column of absolute Frobenius-norm estimates, one per
%                 evaluated state (one for 'final'). These estimate
%                 floating-point propagation error before detection or
%                 summation, not rigorous bounds
%
% Note: The retained-space calculation avoids rebuilding the basis and applies
%       neither reference division nor receiver phase.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cce_evolution.m>

function [answer,state_error]=cce_evolution(spin_system,L,coil,rho,timestep,nsteps,output)

% Reject unsupported representation/output pairs before propagation
grumble(spin_system,L,coil,rho,timestep,nsteps,output);
projected=iscell(L);
hilbert=~projected&&strcmp(spin_system.bas.formalism,'zeeman-hilb');
if projected
    d=spin_system.cce.bath_dimension;
else
    d=spin_system.cce.dimension;
end
if iscell(coil)
    coils=coil;
else
    coils={coil};
end

% Keep the established eigenvalue propagation for coherent retained systems
if ~projected&&~hilbert
    L=full(L);
end
if projected
    [va,ea]=eig(full((L{1}+L{1}')/2),'vector');
    [vb,eb]=eig(full((L{2}+L{2}')/2),'vector');
    if ~isempty(L{3})
        generator=-1i*(kron(eye(d),L{1})-kron(L{2}.',eye(d)))+L{3};
    end
elseif hilbert
    [vectors,energies]=eig(full((L+L')/2),'vector');
end

% Allocate only the requested output, preserving stock trajectory orientation
switch output
    case 'observable'
        answer=complex(zeros(nsteps+1,numel(coils)));
    case 'trajectory'
        if hilbert
            answer=complex(zeros(d,d,nsteps+1));
        else
            answer=complex(zeros(d^2,nsteps+1));
        end
    case 'total'
        answer=zeros(size(rho));
    case 'final'
        answer=rho;
end
steps=0:nsteps;
if strcmp(output,'final')
    steps=nsteps;
end

% Estimate state roundoff using the CCE segment arithmetic models
if nargout>1

    % Select the frequency and operation count for this representation
    elapsed=abs(timestep)*steps(:);
    if projected&&isempty(L{3})
        frequency=norm(L{1},1)+norm(L{2},1);
        roundoff=16*d^3;
    elseif hilbert
        frequency=2*norm(L,1);
        roundoff=16*d^3;
    else
        if projected
            frequency=norm(generator,1);
        else
            frequency=norm(L,1);
        end
        roundoff=64*d^2;
    end

    % Match the arithmetic before detection or output storage
    if isa(frequency,'single')||isa(elapsed,'single')||isa(rho,'single')
        roundoff=roundoff*eps('single');
    else
        roundoff=roundoff*eps;
    end
    state_error=roundoff*norm(rho,'fro')*((elapsed>0)+elapsed*frequency);

end

% Propagate each requested state without compounding previous time samples
for step=steps

    % Evaluate from the original state to avoid cumulative time-step drift
    time=step*timestep;
    if time==0

        % Return the initial state without propagation
        state=rho;

    elseif projected

        % Select unitary or dissipative conditional evolution
        if isempty(L{3})

            % Propagate the two sides with their conditional Hamiltonians
            ua=va*diag(exp(-1i*ea*time))*va';
            ub=vb*diag(exp(-1i*eb*time))*vb';
            state=ua*reshape(rho,d,d)*ub';
            state=state(:);

        else

            % Apply the full generator to the vectorised state
            state=expm(generator*time)*rho;

        end

    elseif hilbert

        % Propagate the density matrix in the eigenbasis
        propagator=vectors*diag(exp(-1i*energies*time))*vectors';
        state=propagator*rho*propagator';

    else

        % Propagate the Liouville vector
        state=expm(-1i*L*time)*rho;

    end

    % Detection is conjugate-linear in the coil, including non-Hermitian coils
    switch output
        case 'observable'
            for k=1:numel(coils)
                answer(step+1,k)=coils{k}(:)'*state(:);
            end
        case 'trajectory'
            if hilbert
                answer(:,:,step+1)=state;
            else
                answer(:,step+1)=state;
            end
        case 'total'
            answer=answer+state;
        case 'final'
            answer=state;
    end

end

end

% Validate dimensions and explicit evolution semantics
function grumble(system,L,coil,rho,timestep,nsteps,output)
if ~isstruct(system)||~isfield(system,'cce')||~isfield(system.cce,'sites')
    error('cce_evolution:system','A native retained subsystem is required.');
end
if ~isnumeric(timestep)||~isreal(timestep)||~isscalar(timestep)||~isfinite(timestep)||...
   ~isnumeric(nsteps)||~isreal(nsteps)||~isscalar(nsteps)||~isfinite(nsteps)||...
   nsteps<0||nsteps~=fix(nsteps)||~ischar(output)||...
   ~ismember(output,{'final','trajectory','observable','total'})
    error('cce_evolution:output','Use a finite time step, integer count and supported output.');
end
if ~isnumeric(rho)||any(~isfinite(rho),'all')
    error('cce_evolution:state','The initial state must be finite numeric data.');
end
if iscell(L)
    if numel(L)~=3
        error('cce_evolution:branches','Supply the two branch Hamiltonians and the dissipator.');
    end
    d=system.cce.bath_dimension;
    if ~isequal(size(rho),[d^2 1])||~isequal(size(L{1}),[d d])||...
       ~isequal(size(L{2}),[d d])||any(~isfinite(L{1}),'all')||...
       any(~isfinite(L{2}),'all')||(~isempty(L{3})&&...
       (~isequal(size(L{3}),[d^2 d^2])||any(~isfinite(L{3}),'all')))
        error('cce_evolution:branches','Projected branch dimensions must match the bath block.');
    end
    if norm(L{1}-L{1}','fro')>d*eps(max(1,norm(L{1},'fro')))||...
       norm(L{2}-L{2}','fro')>d*eps(max(1,norm(L{2},'fro')))
        error('cce_evolution:hermiticity','Hilbert branch generators must be Hermitian.');
    end
elseif strcmp(system.bas.formalism,'zeeman-hilb')
    d=system.cce.dimension;
    if ~isnumeric(L)||any(~isfinite(L),'all')||~isequal(size(L),[d d])||...
       ~isequal(size(rho),[d d])
        error('cce_evolution:hilbert','Hilbert generators and states must be square retained matrices.');
    end
    if norm(L-L','fro')>d*eps(max(1,norm(L,'fro')))
        error('cce_evolution:hermiticity','Hilbert branch generators must be Hermitian.');
    end
elseif strcmp(system.bas.formalism,'zeeman-liouv')
    d=system.cce.dimension;
    if ~isnumeric(L)||any(~isfinite(L),'all')||~isequal(size(L),[d^2 d^2])||...
       ~isequal(size(rho),[d^2 1])
        error('cce_evolution:liouville','Liouville generators act on column-major density vectors.');
    end
else
    error('cce_evolution:formalism','Only complete Zeeman representations are supported.');
end
if strcmp(output,'observable')
    if ~iscell(coil)
        coil={coil};
    end
    if isempty(coil)||~all(cellfun(@(x)isnumeric(x)&&numel(x)==d^2&&...
                                 all(isfinite(x),'all'),coil))
        error('cce_evolution:coil','Every detector must match the propagated state.');
    end
end
elements=numel(rho);
if strcmp(output,'trajectory')
    elements=elements*(nsteps+1);
end
if strcmp(output,'observable')
    elements=numel(coil)*(nsteps+1);
end
bytes=16*(12*d^2+elements);
if (iscell(L)&&~isempty(L{3}))||...
   (~iscell(L)&&strcmp(system.bas.formalism,'zeeman-liouv'))
    bytes=bytes+16*4*d^4;
end
if bytes>system.tols.cce_mem
    error('cce:memory','Propagation exceeds sys.tols.cce_mem.');
end
end

