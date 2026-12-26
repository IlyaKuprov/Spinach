% Internal acquisition for native free evolution and driven experiments.
% Syntax:
%
%   [answer,aux]=cce_acquire(spin_system,parameters,H,R,K)
%
% Parameters:
%
%   spin_system            - retained subsystem returned by cce_subsystem
%
%   parameters.times       - elapsed times in seconds
%
%   parameters.rho0        - initial density matrix of the observed spins
%
%   parameters.coil        - explicit observed-spin detector
%
%   parameters.transition  - transition for preparation and detection in the
%                            absence of explicit matrices or descriptors
%
%   parameters.preparation - state descriptor for cce_observation
%
%   parameters.detection   - detector descriptor for cce_observation
%
%   parameters.normalized  - normalise the signal (default true for signals)
%
%   parameters.output      - 'signal', 'observable', or 'density'; density
%                            requires generalised CCE
%
%   parameters.drive       - finite pulses, compiled internally
%
%   parameters.refocusing  - ideal refocusing pulses
%
%   parameters.train       - pulse train declaration
%
%   parameters.cce         - resolved cluster expansion settings
%
%   H                      - angular-frequency Hamiltonian or projected pair of
%                            branch Hamiltonians from cce_generators
%
%   R                      - relaxation generator or projected dissipator
%
%   K                      - kinetics generator in L=H+1i*R+1i*K
%
% Outputs:
%
%   answer - one row per elapsed time, with one column per detector or the
%            column-vectorised observed density
%
%   aux    - optional coherent spectral residuals and absolute error bounds
%
% Note: No pulse or receiver is implicit. Caller-supplied sequence fields are
%       rejected even when empty. Drift and relaxation remain active during
%       drives; overlapping drives add. Projected drives are unsupported.
%
% Note: Ideal and static-exterior Hilbert segments use cce_segments. Pure
%       finite drives use streamed propagation. Finite Hilbert controls use
%       segmentwise expm with the arithmetic bound
%       16*d^3*eps*sum(1+abs(dt)*norm(H,2)), including the initial
%       zero-duration interval.
%
% Note: Projected propagation carries a coherence block, not a density. For
%       coherent projected FIDs the explicit receiver's Hilbert-Schmidt norm
%       and the reference divisor scale the state error estimate.
%
% Note: Master-equation generators retain dense arithmetic. GKSL relaxation
%       uses stock exponential action with the estimate
%       64*eps*n*(1+norm(L,1)*time), scaled by the detector and reference.
%       Projected master evolution uses unit scale for normalised signals
%       and the initial signal magnitude for raw signals. Finite Liouville
%       drives sum the estimate over nonzero intervals.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cce_acquire.m>

function [answer,aux]=cce_acquire(spin_system,parameters,H,R,K)

% Set the experiment-owned normalisation and density detector defaults
if ~isfield(parameters,'normalized')
    parameters.normalized=true;
end
if isfield(parameters,'output')&&strcmp(parameters.output,'density')
    parameters.normalized=false;
    if ~isfield(parameters,'coil')
        parameters.coil=eye(spin_system.cce.observed_dimension);
    end
end

% Validate preparation and detection before compiling physical controls
grumble(spin_system,parameters,H,R,K);
events=cce_pulse_events(parameters);
[rho0,coil,reference,meta]=cce_observation(spin_system,parameters);
selected=~isfield(parameters,'coil')&&~isfield(parameters,'detection')&&isfield(meta,'transition');

% Preserve the projected spectral action for a selected-transition FID
if iscell(H)&&isempty(R)&&~strcmp(spin_system.bas.formalism,'zeeman-liouv')&&...
   ~(isfield(parameters,'output')&&strcmp(parameters.output,'density'))&&isempty(events)&&...
   ~isfield(parameters,'coil')&&~isfield(parameters,'detection')&&...
   ~isfield(parameters,'bath_operator')

    % Diagonalise each bath Hamiltonian once in its original numerical convention
    [va,ea]=eig(full((H{1}+H{1}')/2),'vector');
    [vb,eb]=eig(full((H{2}+H{2}')/2),'vector');

    % Measure residuals and loss of orthogonality
    ra=norm(H{1}*va-va.*ea.','fro');
    rb=norm(H{2}*vb-vb.*eb.','fro');
    oa=norm(va'*va-eye(size(H{1})),'fro');
    ob=norm(vb'*vb-eye(size(H{2})),'fro');
    residual=max(ra,rb);
    orthogonality=max(oa,ob);

    % Construct the bath product state
    rho=1;
    for k=1:numel(spin_system.cce.bath_rho)
        rho=kron(rho,spin_system.cce.bath_rho{k});
    end

    % Allocate the signal and its error bounds
    answer=complex(zeros(numel(parameters.times),1));
    bounds=zeros(size(answer));

    % Keep the branch multiplication order and forward bound of the reference
    for n=1:numel(parameters.times)

        % Construct the two branch propagators
        time=parameters.times(n);
        ua=eye(spin_system.cce.bath_dimension);
        ub=ua;
        if time~=0
            ua=((va.*exp(-1i*time*ea).')*va')*ua;
            ub=((vb.*exp(-1i*time*eb).')*vb')*ub;
        end

        % Record the projected FID sample and estimate its propagation error
        answer(n)=trace(ua*rho*ub');
        operations=12*spin_system.cce.bath_dimension^3;
        gamma=operations*eps/(1-operations*eps);
        bounds(n)=2*time*(residual+spin_system.cce.roundoff_bound)+4*orthogonality+...
                  gamma*(1+time*spin_system.cce.hamiltonian_norm);

    end

    % Restore the unnormalised signal scale if requested
    if ~meta.normalized
        answer=answer*reference;
        bounds=bounds*abs(reference);
    end

    % Return spectral diagnostics
    aux=struct('abs_error_bound',bounds,'eigen_residual',residual,...
               'orthogonality_residual',orthogonality,...
               'hamiltonian_bound',spin_system.cce.roundoff_bound,...
               'backend',spin_system.cce.backend);
    return

end

% Select the detector layout and retained generator representation
if ~iscell(coil)
    detectors={coil};
else
    detectors=coil;
end
if iscell(H)
    generator=[H {R}];
else
    generator=H+1i*R+1i*K;
end

% Allocate the requested output representation
density=isfield(parameters,'output')&&strcmp(parameters.output,'density');
if density
    answer=complex(zeros(numel(parameters.times),spin_system.cce.observed_dimension^2));
else
    answer=complex(zeros(numel(parameters.times),numel(reference)));
end

% Compile experiment-owned finite drives once for this retained subsystem
segments=struct();
segmented=false;
if ~isempty(events)

    % Select segmented propagation for this event set
    segmented=strcmp(spin_system.bas.formalism,'zeeman-hilb')&&...
              (any(strcmp({events.type},'ideal'))||strcmp(parameters.cce.meanfield,'static')||...
               any(~ismember([events.target],spin_system.cce.ids)));

    % Prepare segmented or streamed evolution for the declared controls
    if segmented

        % Compile the retained segments
        segments=cce_segments(spin_system,parameters,H,events);

    else

        % Allocate event times and a Hilbert representation for local operators
        starts=zeros(numel(events),numel(parameters.times));
        drives=cell(1,numel(events));
        local=spin_system;
        local.bas.formalism='zeeman-hilb';
        for k=1:numel(events)

            % Build each retained target drive in its declared Cartesian direction
            e=events(k);
            axis=e.axis;
            if ischar(axis)
                axis=double('xyz'==axis);
            end

            % Assemble the Cartesian drive on each target
            detuning=e.detuning;
            drive=sparse(spin_system.cce.dimension,spin_system.cce.dimension);
            for target=e.target

                % Sum the Cartesian components
                for a=1:3

                    % Include detuning in the longitudinal component
                    names={'Lx','Ly','Lz'};
                    weight=e.amplitude*axis(a);
                    if a==3
                        weight=weight+detuning;
                    end
                    if weight~=0
                        drive=drive+weight*cce_operator(local,names{a},target);
                    end

                end

            end

            % Lift the drive to Liouville space when necessary
            if strcmp(spin_system.bas.formalism,'zeeman-liouv')
                drive=kron(speye(spin_system.cce.dimension),drive)-kron(drive.',speye(spin_system.cce.dimension));
            end
            drives{k}=drive;

            % Locate the drive on each time axis
            if strcmp(e.placement,'fraction'), starts(k,:)=e.at*parameters.times;
            else
                starts(k,:)=e.at;
            end

        end

    end

end

% Reuse the coherent spectrum and retain its measured numerical diagnostics
aux=struct();
controlled=~isempty(events)&&~iscell(H)&&strcmp(spin_system.bas.formalism,'zeeman-hilb');
if controlled
    aux.abs_error_bound=zeros(size(answer));
    if segmented
        aux.segments=segments;
    end
    aux.density=complex(zeros(spin_system.cce.observed_dimension,spin_system.cce.observed_dimension,numel(parameters.times)));
end

% Classify the uncontrolled and Liouville propagation paths
coherent=isempty(events)&&~iscell(H)&&strcmp(spin_system.bas.formalism,'zeeman-hilb');
projected_me=iscell(H)&&strcmp(spin_system.bas.formalism,'zeeman-liouv');
driven_liouville=~isempty(events)&&~iscell(H)&&strcmp(spin_system.bas.formalism,'zeeman-liouv');
liouville=isempty(events)&&(projected_me||(~iscell(H)&&...
          strcmp(spin_system.bas.formalism,'zeeman-liouv')));
if projected_me

    % Construct the projected coherence generator
    db=spin_system.cce.bath_dimension;
    generator=kron(eye(db),H{1})-kron(H{2}.',eye(db));
    if ~isempty(R)
        generator=generator+1i*R;
    end

    % Apply the initial signal normalisation
    if meta.normalized
        rho0=rho0/meta.initial_signal;
        reference=1;
    end

end

% Convert projected bath-coherence errors to trace-detector units
if iscell(H)&&~projected_me
    scale=norm(coil,'fro')/abs(meta.normalization_divisor);
    aux.abs_error_bound=zeros(size(answer));
    aux.error_bound_kind='floating_point_estimate';
end

% Preserve the stock density action and its arithmetic estimate
if liouville||driven_liouville

    % Prepare the stock propagation engine
    if liouville
        engine=spin_system;
        engine.bas.formalism='sphten-liouv';
        engine.tols.prop_chop=0;
    end

    % Select the detector scale for the error estimate
    scale=ones(1,size(answer,2));
    if projected_me

        % The projected reference already includes the receiver gain
        if ~meta.normalized
            scale=abs(meta.initial_signal);
        end

    elseif ~density

        % Extract detector norms on the observed subsystem
        if ~selected

            % Recover the observed block of each detector
            db=spin_system.cce.bath_dimension;
            dc=spin_system.cce.observed_dimension;
            for k=1:numel(detectors)
                detector=reshape(detectors{k},dc*db,dc*db);
                scale(k)=norm(detector(1:db:end,1:db:end),2);
            end

        end

        % Account for receiver normalisation
        if meta.normalized
            scale=scale./abs(reference);
        end

    end

    % Allocate driven bounds or estimate the free evolution error
    if driven_liouville
        aux.abs_error_bound=zeros(size(answer));
    else
        argument=norm(-1i*generator,1)*parameters.times(:);
        aux.abs_error_bound=(64*eps*size(generator,1)*(1+argument))*scale;
    end
    aux.error_bound_kind='floating_point_estimate';

end

% Measure coherent spectral residuals without changing the Hamiltonian
if coherent

    % Require a finite Hermitian generator
    if any(~isfinite(generator),'all')||...
       norm(generator-generator','fro')>size(generator,1)*eps(max(1,norm(generator,'fro')))
        error('cce_evolution:hermiticity','Hilbert generators must be finite and Hermitian.');
    end

    % Diagonalise the Hermitian part and retain the spectral diagnostics
    [vectors,energies]=eig(full((generator+generator')/2),'vector');
    aux.eigen_residual=norm(H*vectors-vectors.*energies.','fro');
    aux.orthogonality_residual=norm(vectors'*vectors-eye(size(generator)),'fro');
    aux.hamiltonian_bound=spin_system.cce.roundoff_bound;
    aux.backend=spin_system.cce.backend;

    % Estimate the error at each observation time
    operations=12*size(generator,1)^3;
    gamma=operations*eps/(1-operations*eps);
    bounds=2*parameters.times(:)*(aux.eigen_residual+aux.hamiltonian_bound)+...
           4*aux.orthogonality_residual+...
           gamma*(1+parameters.times(:)*norm(generator,'fro'));

    % Convert state error to output units
    if density
        scale=ones(1,spin_system.cce.observed_dimension^2);
    else
        scale=cellfun(@(op)norm(op,2),detectors(:).');
        if meta.normalized
            scale=scale./abs(reference);
        end
    end
    aux.abs_error_bound=bounds.*scale;

end

% Every requested elapsed time starts from the same prepared density matrix
for n=1:numel(parameters.times)

    % Propagate the original state to this elapsed time
    if coherent

        % Act with the coherent Hilbert propagator
        if parameters.times(n)==0
            rho=rho0;
        else
            u=vectors*diag(exp(-1i*energies*parameters.times(n)))*vectors';
            rho=u*rho0*u';
        end

    elseif liouville

        % Select full-propagator or exponential-action Liouville evolution
        if isfield(parameters.cce,'propagator')&&...
           strcmp(parameters.cce.propagator,'stock')

            % Apply the full propagator
            rho=propagator(engine,generator,parameters.times(n))*rho0;

        else

            % Apply the exponential action, sparse without projection or jumps
            action=generator;
            if ~projected_me&&(~isfield(parameters,'bath_jumps')||isempty(parameters.bath_jumps))
                action=sparse(action);
            end
            rho=step(engine,action,rho0,parameters.times(n));

        end

    elseif isempty(events)

        % Evolve the projected coherence
        [rho,bound]=cce_evolution(spin_system,generator,[],rho0,parameters.times(n),1,'final');
        aux.abs_error_bound(n)=bound*scale;

    else

        % Propagate across the declared drives
        if segmented

            % Start from the prepared density
            rho=rho0;
            scale=0;
            for k=1:numel(segments.durations{n})

                % Apply the segment evolution and pulse, tracking roundoff
                ham=segments.hamiltonians{n}{k};
                dt=segments.durations{n}(k);
                pulse_prop=segments.pulses{n}{k}*expm(-1i*dt*ham);
                rho=pulse_prop*rho*pulse_prop';
                scale=scale+1+abs(dt)*norm(full(ham),2);

            end

            % Convert the accumulated scale to a bound
            bound=16*spin_system.cce.dimension^3*eps*scale;

        else

            % Stream finite drive intervals
            [rho,bound]=driven_evolution(spin_system,generator,rho0,parameters.times(n),...
                                        events,starts(:,n),drives);

        end

        % Scale the bound for the requested observations
        if controlled

            % Choose density or signal error units
            if density

                % Store the density bound
                aux.abs_error_bound(n,:)=bound;

            else

                % Scale by the receiver norms
                norms=cellfun(@(detector)norm(full(detector),2),detectors(:).');
                if meta.normalized
                    norms=norms./abs(reference);
                end
                aux.abs_error_bound(n,:)=bound*norms;

            end

        elseif driven_liouville

            % Scale the Liouville estimate
            aux.abs_error_bound(n,:)=bound*scale;

        end

    end

    % Trace out the bath before applying observed-spin detection
    if density||~iscell(H)

        % Trace out the bath and keep the reduced density for controlled runs
        dc=spin_system.cce.observed_dimension;
        db=spin_system.cce.bath_dimension;
        blocks=reshape(full(rho),[db dc db dc]);
        blocks=reshape(permute(blocks,[1 3 2 4]),[db*db dc*dc]);
        observed=reshape(sum(blocks(1:db+1:db*db,:),1),[dc dc]);
        if controlled
            aux.density(:,:,n)=observed;
        end

        % Record the density or the detector signal
        if density

            % Return the vectorised density
            answer(n,:)=observed(:).';

        else

            % Evaluate each observed-spin detector
            for k=1:numel(detectors)

                % Project onto the selected transition or contract the detector
                if selected
                    value=exp(-1i*meta.receiver_phase)*(meta.transition.alpha'*observed*meta.transition.beta);
                else
                    detector=reshape(detectors{k},dc*db,dc*db);
                    detector=detector(1:db:end,1:db:end);
                    value=trace(detector'*observed);
                end

                % Normalise and record the signal
                if meta.normalized
                    value=value/reference(k);
                end
                answer(n,k)=value;

            end

        end

    else

        % Evaluate the projected bath trace for each detector
        for k=1:numel(detectors)

            % Contract the detector with the propagated coherence
            value=conj(detectors{k}(1))*trace(reshape(rho,spin_system.cce.bath_dimension,[]));
            if meta.normalized
                value=value/reference(k);
            end
            answer(n,k)=value;

        end

    end

end

end

% Split every observation interval at drive starts and stops
function [rho,bound]=driven_evolution(system,L,rho,total,events,starts,drives)

% Include every drive boundary inside this observation interval
stops=starts+reshape([events.duration],[],1);
scale=0;
coherent=strcmp(system.bas.formalism,'zeeman-hilb');
boundaries=unique([0;total;starts(starts>0&starts<total);stops(stops>0&stops<total)]);
if coherent
    boundaries=[0;boundaries];
end

% Propagate across drive intervals and accumulate the arithmetic error scale
for k=1:numel(boundaries)-1

    % Add simultaneously active drives without changing multiplication order
    left=boundaries(k);
    right=boundaries(k+1);
    generator=L;
    midpoint=(left+right)/2;
    active=find(starts<=midpoint&stops>midpoint&right~=left);
    for n=reshape(active,1,[])
        generator=generator+drives{n};
    end

    % Apply the interval evolution and accumulate its error scale
    if coherent
        propagator=eye(size(generator))*expm(-1i*(right-left)*generator);
        rho=propagator*rho*propagator';
        scale=scale+1+abs(right-left)*norm(full(generator),2);
    else
        rho=cce_evolution(system,generator,[],rho,right-left,1,'final');
        scale=scale+1+abs(right-left)*norm(generator,1);
    end

end

% Return the Hilbert or Liouville estimate
if coherent
    bound=16*system.cce.dimension^3*eps*scale;
else
    bound=64*eps*size(L,1)*scale;
end

end

% Validate the experiment-owned time axis and retained subsystem
function grumble(spin_system,parameters,H,R,K)
if ~isstruct(spin_system)||~isfield(spin_system,'cce')||...
   ~isfield(spin_system.cce,'sites')||~isstruct(parameters)||...
   ~isfield(parameters,'times')||~isnumeric(parameters.times)||...
   ~isreal(parameters.times)||~isvector(parameters.times)||...
   any(~isfinite(parameters.times))||any(parameters.times<0)||any(diff(parameters.times)<0)
    error('cce_acquire:input','A native retained subsystem and increasing nonnegative times are required.');
end
if isfield(parameters,'sequence')
    error('cce_acquire:sequence','Use finite_drive, refocusing_train, or hahn_echo, not parameters.sequence.');
end
if any(isfield(parameters,{'refocusing','train'}))&&~strcmp(spin_system.bas.formalism,'zeeman-hilb')
    error('cce_acquire:controls','Ideal refocusing requires generalized Hilbert dynamics.');
end
if ~(isnumeric(H)||iscell(H))||~isnumeric(R)||~isnumeric(K)
    error('cce_acquire:generators','Supply conventional or tagged projected generators.');
end
if isfield(parameters,'output')&&strcmp(parameters.output,'density')&&iscell(H)
    error('cce_acquire:density','Projected branches do not return a density matrix.');
end
events=cce_pulse_events(parameters);
if ~isempty(events)&&iscell(H)
    error('cce_acquire:projection','Finite controls require generalized dynamics.');
end
if ~strcmp(spin_system.bas.formalism,'zeeman-hilb')&&...
   any(~ismember([events.target],spin_system.cce.ids))
    error('cce_acquire:exterior','Finite drives require retained target spins.');
end
end

