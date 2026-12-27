% Ideal Hahn echo; one pi pulse at half the elapsed time.
%
% Syntax:
%
%           [E,aux]=hahn_echo(spin_system,parameters,H,R,K)
%
% Parameters:
%
%     spin_system - retained subsystem supplied by clexpn
%
%     parameters  - experiment settings described below
%
%     H,R,K       - conventional generators, or the projected branch pair in H
%
% Outputs:
%
%     E   - complex time-by-detector response; density output has
%           column-vectorised observed-density rows when supported
%
%     aux - retained propagation and numerical-error diagnostics
%
% parameters.times contains total sequence durations in seconds. The
% selected transition is required for ideal refocusing. rho0 or preparation
% sets the initial state; coil sets the receiver independently. The flag
% normalized defaults to true and divides the signal by the detected
% initial reference. The companion CPMG
% experiment requires nloops; bath_pumped_hahn requires pump.center, halfwidth,
% units (Hz or rad/s), fraction, and allow_empty, with optional sites/species.
% Ideal refocusing acts on the selected transition about x. H,R,K are the
% conventional generators, or the projected branch pair with its dissipator.
% Detection uses a fixed physical receiver: an odd manifold interchange takes
% the bath-coherence adjoint, including the prepared coherence, before detection.
%
% output=density returns column-vectorised generalised observed density.
% It requires a physical initial density and does not normalise a receiver.
%
% cce.propagator='expm' selects direct segment exponentials for
% generalised Hilbert evolution, retaining the segment arithmetic bound.
% The default reuses a Hermitian eigensystem across the time grid.
% Optional refocusing is a scalar descriptor with spins, operator (a
% Hermitian integrated rotation generator), and either fraction in [0,1]
% or time in seconds. Pulses beyond a sample endpoint are omitted. It
% replaces the default observed pi pulse; omitted bath sites are inactive
% only without a static exterior field. Joint observed/bath pulses are refused.
% Projected pulses must preserve or interchange the selected manifolds.
% Alternatively, refocusing.axis and angle specify a physical Cartesian
% rotation. A one-site exterior Cartesian pulse updates its product density
% and subsequent static mean field; generalised Hilbert propagation then uses
% direct segment exponentials. Exterior explicit operator pulses remain refused.
% aux.pulse_time and aux.pulse_applied record sample-specific control timing.
% Optional aux contains spectral/error diagnostics for coherent projected echoes.
% The interval fallback estimates free propagation and numerical pulse actions,
% before readout rounding. For density output each partial-trace component
% has Frobenius sensitivity sqrt(bath_dimension).
%
% Generalised unitary Zeeman-Hilbert echoes retain observed density matrices,
% spectral residuals, and absolute forward-error bounds in aux. The response
% remains time-by-detector, or column-vectorised observed density by time.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=hahn_echo.m>

function [E,aux]=hahn_echo(spin_system,parameters,H,R,K)

% Set the declared signal normalisation default
if ~isfield(parameters,'normalized')
    parameters.normalized=true;
end

% Validate the experiment inputs
grumble(spin_system,parameters,H,R,K);

% Resolve signal or observed-density output
density=isfield(parameters,'output')&&strcmp(parameters.output,'density');
if density

    % Configure observed-density output
    parameters.normalized=false;
    if ~isfield(parameters,'coil')
        parameters.coil=eye(spin_system.cce.observed_dimension);
    end

end

% Prepare the state and detectors
[rho0,coil,reference,meta]=cce_observation(spin_system,parameters);
if ~iscell(coil)
    coil={coil};
end
projected=iscell(H);
E=complex(zeros(numel(parameters.times),numel(reference)));
aux=struct();

% Conjugate the prepared coherence, but leave the detector and reference fixed
inverted=0;
if projected

    % Detect the conjugated initial coherence with the fixed receiver
    detector=coil{1}(1);
    if detector~=0
        inverted=conj(reference/conj(detector))*conj(detector);
    end
    if meta.normalized
        inverted=inverted/reference;
    end

end

% Allocate density output and select the generator
if density
    E=complex(zeros(numel(parameters.times),spin_system.cce.observed_dimension^2));
end
if projected
    generator=[H {R}];
else
    generator=H+1i*R+1i*K;
end

% Build ideal observed-spin transition pulses without a global bath basis
dc=spin_system.cce.observed_dimension;
db=spin_system.cce.bath_dimension;
a=spin_system.cce.transition.alpha;
b=spin_system.cce.transition.beta;
rotation=expm(-1i*pi*kron((a*b'+b*a')/2,eye(db)));

% Locate the refocusing event
positions=parameters.times/2;
h_after=H;
if isfield(parameters,'refocusing')

    % Read the physical pulse and its timing
    pulse=parameters.refocusing;
    if isfield(pulse,'fraction')
        positions=pulse.fraction*parameters.times;
    else
        positions=repmat(pulse.time,size(parameters.times));
    end
    if isfield(pulse,'axis')

        % Select the expm propagator for bath pulses under a static mean field
        if strcmp(parameters.cce.meanfield,'static')&&any(ismember(pulse.spins,parameters.cce.bath_spins))
            parameters.cce.propagator='expm';
        end

        % Resolve the Cartesian axis
        axis=pulse.axis;
        if ischar(axis)
            axis=double('xyz'==axis);
        end
        generator=zeros(dc*db);
        local=spin_system;
        local.bas.formalism='zeeman-hilb';
        for id=intersect(pulse.spins,spin_system.cce.ids,'stable')

            % Accumulate the retained physical-spin contribution
            for k=1:3

                % Accumulate the Cartesian rotation generator
                labels={'Lx','Ly','Lz'};
                generator=generator+pulse.angle*axis(k)*cce_operator(local,labels{k},id);

            end

        end

        % Identify omitted spin sites
        exterior=setdiff(pulse.spins,spin_system.cce.ids);
        if ~isempty(exterior)&&strcmp(parameters.cce.meanfield,'static')

            % Update the static field after rotating exterior spins
            configuration=spin_system.cce.configuration;
            configuration=rmfield(configuration,{'expectations','exterior_ids','exterior_expectations'});
            for id=exterior

                % Rotate the exterior product density
                index=find(configuration.bath_ids==id,1);
                operators=pauli(spin_system.comp.mults(id));
                rotation=expm(-1i*pulse.angle*(axis(1)*operators.x+axis(2)*operators.y+axis(3)*operators.z));
                configuration.bath_rho{index}=rotation*configuration.bath_rho{index}*rotation';

            end

            % Rebuild the post-pulse Hamiltonian
            [after,~]=cce_subsystem(spin_system,parameters,spin_system.cce.sites,configuration,[]);
            [h_after,~,~]=cce_generators(after,parameters,[]);
            parameters.cce.propagator='expm';

        end

    elseif isequal(pulse.spins,parameters.observed)

        % Embed the observed-system operator
        generator=kron(pulse.operator,eye(db));

    else

        % Embed the bath pulse operator only if its target spin is retained
        position=find(spin_system.cce.ids==pulse.spins,1);
        if isempty(position)
            generator=zeros(dc*db);
        else
            dims=spin_system.comp.mults(spin_system.cce.ids);
            generator=kron(eye(prod(dims(1:position-1))),...
                           kron(pulse.operator,eye(prod(dims(position+1:end)))));
        end

    end

    % Exponentiate the integrated pulse generator
    rotation=expm(-1i*generator);

end

% Retain spectral manifold propagation for a supported ideal pulse
if projected&&~density&&isempty(R)&&...
   ~strcmp(spin_system.bas.formalism,'zeeman-liouv')&&...
   isfield(spin_system,'cce')&&isfield(spin_system.cce,'hamiltonian_norm')

    % Resolve the branch spectra once, not once per observation time
    [va,ea]=eig(full((H{1}+H{1}')/2),'vector');
    [vb,eb]=eig(full((H{2}+H{2}')/2),'vector');
    ra=norm(H{1}*va-va.*ea.','fro');
    rb=norm(H{2}*vb-vb.*eb.','fro');
    oa=norm(va'*va-eye(size(H{1})),'fro');
    ob=norm(vb'*vb-eye(size(H{2})),'fro');
    residual=max(ra,rb);
    orthogonality=max(oa,ob);
    db=spin_system.cce.bath_dimension;

    % Resolve whether the physical pulse preserves or interchanges the manifolds
    transition=spin_system.cce.transition;
    pa=kron(transition.alpha,eye(db));
    pb=kron(transition.beta,eye(db));
    aa=pa'*rotation*pa;
    ab=pa'*rotation*pb;
    ba=pb'*rotation*pa;
    bb=pb'*rotation*pb;
    tolerance=spin_system.cce.dimension^3*eps;
    if norm(aa,'fro')+norm(bb,'fro')<=tolerance
        swap=true;
        pair={ba,ab};
    elseif norm(ab,'fro')+norm(ba,'fro')<=tolerance
        swap=false;
        pair={aa,bb};
    else
        error('hahn_echo:manifolds','The pulse must preserve or interchange the selected spin manifolds.');
    end
    if max(norm(pair{1}'*pair{1}-eye(db),'fro'),norm(pair{2}'*pair{2}-eye(db),'fro'))>tolerance
        error('hahn_echo:manifolds','The pulse must not leak outside the selected spin manifolds.');
    end

    % Assemble the retained product bath density
    rho_b=1;
    for id=spin_system.cce.sites

        % Accumulate the retained physical-spin contribution
        where=find(spin_system.cce.configuration.bath_ids==id,1);
        rho_b=kron(rho_b,spin_system.cce.configuration.bath_rho{where});

    end

    % Keep the branch-product order and zero-time convention explicit
    E=complex(zeros(numel(parameters.times),1));
    bounds=zeros(size(E));
    for n=1:numel(parameters.times)

        % Propagate and detect the current observation time
        time=parameters.times(n);
        swapped=false;
        if time==0

            % Use the unevolved bath trace
            value=trace(rho_b);

        else

            % Compose the two branch propagators around the pulse
            ua=eye(db);
            ub=eye(db);
            previous=0;
            if positions(n)<=time

                % Propagate to the pulse and apply the branch rotations
                dt=positions(n);
                ua=((va.*exp(-1i*dt*ea).')*va')*ua;
                ub=((vb.*exp(-1i*dt*eb).')*vb')*ub;
                ua=pair{1}*ua;
                ub=pair{2}*ub;
                swapped=swap;
                previous=dt;

            end

            % Complete the two branch propagators
            dt=time-previous;
            left=(va.*exp(-1i*dt*ea).')*va';
            right=(vb.*exp(-1i*dt*eb).')*vb';
            if swapped
                ua=right*ua;
                ub=left*ub;
            else
                ua=left*ua;
                ub=right*ub;
            end
            value=trace(ua*rho_b*ub');

        end

        % Apply the fixed receiver convention
        if swapped
            value=conj(value)*inverted;
        elseif ~meta.normalized
            value=value*reference;
        end
        E(n)=value;

        % Estimate propagation roundoff
        operations=20*db^3;
        gamma=operations*eps/(1-operations*eps);
        bounds(n)=2*time*(residual+spin_system.cce.roundoff_bound)+8*orthogonality+...
                  gamma*(1+time*spin_system.cce.hamiltonian_norm);

    end

    % A selected-transition detector scales only unnormalised responses
    if ~meta.normalized
        bounds=bounds*abs(reference);
    end

    % Retain numerical propagation diagnostics
    aux=struct('abs_error_bound',bounds,'eigen_residual',residual,...
               'orthogonality_residual',orthogonality,...
               'hamiltonian_bound',spin_system.cce.roundoff_bound,...
               'backend',spin_system.cce.backend);

    % Record the pulse timing
    aux.pulse_time=positions;
    aux.pulse_applied=parameters.times>0&positions<=parameters.times;
    return

end

% Keep ideal master-equation propagation on the native stock action path
if strcmp(spin_system.bas.formalism,'zeeman-liouv')||(projected&&~isempty(R))

    % Preserve column-major density ordering and the Spinach generator sign
    dc=spin_system.cce.observed_dimension;
    db=spin_system.cce.bath_dimension;
    projected=iscell(H);
    if projected

        % Construct the projected coherence generator
        G=-1i*(kron(eye(db),H{1})-kron(H{2}.',eye(db)));
        if ~isempty(R)
            G=G+R;
        end

        % Construct the generator for the adjoint bath coherence
        flip=reshape(1:db^2,db,db).';
        flip=flip(:);
        alternate=conj(G(flip,flip));

        % Project the pulse onto the selected manifolds
        a=kron(spin_system.cce.transition.alpha,eye(db));
        b=kron(spin_system.cce.transition.beta,eye(db));
        aa=a'*rotation*a;
        ab=a'*rotation*b;
        ba=b'*rotation*a;
        bb=b'*rotation*b;
        tolerance=100*eps*spin_system.cce.dimension;
        if norm(ab,'fro')+norm(ba,'fro')<tolerance
            pair={aa,bb};
            swapped=false;
        elseif norm(aa,'fro')+norm(bb,'fro')<tolerance
            pair={ba,ab};
            swapped=true;
        else
            error('hahn_echo:manifolds','The pulse must preserve or interchange the selected spin manifolds.');
        end
        if norm(pair{1}'*pair{1}-eye(db),'fro')+...
           norm(pair{2}'*pair{2}-eye(db),'fro')>tolerance
            error('hahn_echo:manifolds','The pulse must not leak outside the selected spin manifolds.');
        end

        % Assemble and vectorise the initial bath density
        rho0=1;
        for state=spin_system.cce.bath_rho
            rho0=kron(rho0,state{1});
        end
        rho0=rho0(:);
        E=complex(zeros(numel(parameters.times),1));

    else

        % Use the full Liouville generator
        G=-1i*H+R+K;
        if ~isfield(parameters,'bath_jumps')||isempty(parameters.bath_jumps)
            G=sparse(G);
        end
        E=complex(zeros(numel(parameters.times),numel(meta.normalization_divisor)));
        if density
            E=complex(zeros(numel(parameters.times),dc^2));
        end

    end

    % Select the stock action propagator engine
    engine=spin_system;
    engine.bas.formalism='sphten-liouv';
    engine.tols.prop_chop=0;
    aux.density=complex(zeros(dc,dc,numel(parameters.times)));
    if projected
        aux.density=[];
    end

    % Use the same stock exponential action on both sides of the ideal rotation
    for n=1:numel(parameters.times)

        % Propagate and detect the current observation time
        time=parameters.times(n);
        vector=rho0;
        generator=G;
        previous=0;
        if time>0&&positions(n)<=time

            % Propagate to the pulse and rotate the density
            previous=positions(n);
            if isfield(parameters.cce,'propagator')&&strcmp(parameters.cce.propagator,'stock')
                vector=propagator(engine,1i*G,previous)*vector;
            else
                vector=step(engine,1i*G,vector,previous);
            end
            if projected

                % Apply the retained branch rotations
                rho=reshape(vector,db,db);
                rho=pair{1}*rho*pair{2}';
                if swapped
                    generator=alternate;
                end

            else

                % Rotate the full retained density
                rho=reshape(vector,dc*db,dc*db);
                rho=rotation*rho*rotation';

            end
            vector=rho(:);

        end

        % Complete the remaining free interval
        if isfield(parameters.cce,'propagator')&&strcmp(parameters.cce.propagator,'stock')
            vector=propagator(engine,1i*generator,time-previous)*vector;
        else
            vector=step(engine,1i*generator,vector,time-previous);
        end
        if projected

            % Detect the projected coherence
            E(n)=trace(reshape(vector,db,db));
            if time>0&&positions(n)<=time&&swapped
                E(n)=conj(E(n))*inverted;
            elseif ~meta.normalized
                E(n)=E(n)*meta.initial_signal;
            end

        else

            % Trace out the bath before detection
            rho=reshape(vector,dc*db,dc*db);
            observed=complex(zeros(dc));
            for a=1:dc

                % Trace over bath states for each observed-spin row
                for b=1:dc

                    % Evaluate the reduced-density matrix element
                    observed(a,b)=trace(rho((a-1)*db+(1:db),(b-1)*db+(1:db)));

                end

            end

            % Retain the observed density
            aux.density(:,:,n)=observed;
            if density

                % Return the reduced density
                E(n,:)=observed(:).';

            elseif ~isfield(parameters,'coil')&&~isfield(parameters,'detection')

                % Detect the selected transition
                E(n)=exp(-1i*meta.receiver_phase)*(meta.transition.alpha'*observed*...
                     meta.transition.beta)/meta.normalization_divisor;

            else

                % Contract each explicit detector with the density
                for k=1:numel(coil)

                    % Evaluate the fixed physical receiver
                    detector=reshape(coil{k},dc*db,dc*db);
                    detector=detector(1:db:end,1:db:end);
                    E(n,k)=trace(detector'*observed)/meta.normalization_divisor(k);

                end

            end

        end

    end

    % Retain the master-equation arithmetic estimate, not a physical truncation bound
    scale=ones(1,size(E,2));
    if ~projected&&~density

        % Scale the estimate by the receiver norm
        if isfield(parameters,'coil')

            % Measure each observed-spin coil norm for the roundoff estimate
            for k=1:numel(coil)

                % Evaluate the fixed physical receiver
                detector=reshape(coil{k},dc*db,dc*db);
                scale(k)=norm(detector(1:db:end,1:db:end),2);

            end

        end
        scale=scale./abs(meta.normalization_divisor);

    elseif projected&&~meta.normalized

        % Restore the initial signal scale
        scale=abs(meta.initial_signal);

    end

    % Form the time-dependent estimate
    aux.abs_error_bound=(64*eps*size(G,1)*(1+norm(G,1)*parameters.times(:)))*scale;
    aux.error_bound_kind='floating_point_estimate';

    % Record the pulse timing
    aux.pulse_time=positions;
    aux.pulse_applied=parameters.times>0&positions<=parameters.times;
    return

end

% Set the midpoint for the interval fallback
fractions=0.5;

% Reuse one Hermitian spectrum and retain its forward-error diagnostics
if ~projected&&strcmp(spin_system.bas.formalism,'zeeman-hilb')&&...
   ~any(R(:))&&~any(K(:))&&...
   isfield(spin_system,'cce')&&isfield(spin_system.cce,'roundoff_bound')

    % Select direct segments or reuse one Hermitian eigensystem
    direct=isfield(parameters.cce,'propagator')&&...
           strcmp(parameters.cce.propagator,'expm');
    if ~direct

        % Diagonalise the Hermitian generator
        H=(H+H')/2;
        [vectors,energies]=eig(full(H),'vector');
        energies=real(energies);
        residual=norm(H*vectors-vectors.*energies.','fro');
        orthogonality=norm(vectors'*vectors-eye(size(H)),'fro');

    end

    % Allocate densities, signals, and error estimates
    dc=spin_system.cce.observed_dimension;
    db=spin_system.cce.bath_dimension;
    count=numel(parameters.times);
    detectors=cellfun(@(x)x(1:db:end,1:db:end),coil,'UniformOutput',false);
    E=complex(zeros(count,numel(meta.normalization_divisor)));
    if density
        E=complex(zeros(count,dc^2));
    end
    aux.density=complex(zeros(dc,dc,count));
    bounds=zeros(size(E));

    % Spectral and detector norms are constant over the requested time mesh
    operations=20*size(H,1)^3;
    gamma=operations*eps/(1-operations*eps);
    hnorm=norm(H,'fro');
    hbound=spin_system.cce.roundoff_bound;
    detector_norms=cellfun(@(x)norm(x,2),detectors);
    if ~isfield(parameters,'coil')&&~isfield(parameters,'detection')
        detector_norms=1;
    end
    divisors=meta.normalization_divisor;

    % Compose both free intervals and the physical pi rotation in time order
    for n=1:count

        % Propagate and detect the current observation time
        time=parameters.times(n);
        evolution_matrix=eye(size(H));
        if direct

            % Propagate each interval by direct exponentiation
            rho=rho0;
            durations=0;
            scale=0;
            if time>0&&positions(n)<=time
                durations=[0 positions(n) time-positions(n)];
            elseif time>0
                durations=[0 time];
            end
            for k=1:numel(durations)

                % Apply the next free interval and physical rotation
                segment_rotation=eye(size(H));
                if k==2&&positions(n)<=time
                    segment_rotation=rotation;
                end
                segment=H;
                if k==3
                    segment=h_after;
                end
                evolution_matrix=segment_rotation*expm(-1i*durations(k)*segment);
                rho=evolution_matrix*rho*evolution_matrix';
                scale=scale+1+abs(durations(k))*norm(full(segment),2);

            end

        else

            % Evolve with the cached spectrum and any pulse due by readout
            if time>0

                % Accumulate evolution up to the sampling time
                previous=0;
                if positions(n)<=time

                    % Apply the free interval and rotation
                    free=(vectors.*exp(-1i*energies*positions(n)).')*vectors';
                    evolution_matrix=free*evolution_matrix;
                    evolution_matrix=rotation*evolution_matrix;
                    previous=positions(n);

                end
                free=(vectors.*exp(-1i*energies*(time-previous)).')*vectors';
                evolution_matrix=free*evolution_matrix;

            end
            rho=evolution_matrix*rho0*evolution_matrix';

        end

        % Reduce the density over bath states
        observed=complex(zeros(dc));
        for k=1:db

            % Trace over matching bath-state indices
            indices=k:db:dc*db;
            observed=observed+rho(indices,indices);

        end

        % Retain the observed density
        aux.density(:,:,n)=observed;
        if density

            % Return the reduced density
            E(n,:)=observed(:).';

        else

            % Detect the reduced density
            if ~isfield(parameters,'coil')&&~isfield(parameters,'detection')

                % Read the transition coherence
                E(n)=exp(-1i*meta.receiver_phase)*(meta.transition.alpha'*...
                     observed*meta.transition.beta)/divisors;

            else

                % Evaluate the supplied detectors
                for k=1:numel(detectors)
                    E(n,k)=trace(detectors{k}'*observed)/divisors(k);
                end

            end

        end

        % Bound spectral residuals, tensor assembly, and floating-point products
        if direct
            bound=16*size(H,1)^3*eps*scale;
        else
            bound=2*time*(residual+hbound)+...
                  8*orthogonality+gamma*(1+time*hnorm);
        end
        if density

            % Store the componentwise density estimate
            bounds(n,:)=bound;

        else

            % Convert the estimate to detector units
            for k=1:numel(meta.normalization_divisor)

                % Scale the error estimate for each receiver
                bounds(n,k)=bound*detector_norms(k)/abs(divisors(k));

            end

        end

    end

    % Keep generator and propagation evidence alongside the natural response
    aux.abs_error_bound=bounds;
    if ~direct

        % Store the eigensystem diagnostics
        aux.eigen_residual=residual;
        aux.orthogonality_residual=orthogonality;
        aux.hamiltonian_bound=spin_system.cce.roundoff_bound;
        aux.backend=spin_system.cce.backend;

    end

    % Record the pulse timing
    aux.pulse_time=positions;
    aux.pulse_applied=parameters.times>0&positions<=parameters.times;
    return

end

% Convert Frobenius state errors to each detected component
scale=cellfun(@(x)norm(x,'fro'),coil(:).')./abs(meta.normalization_divisor);
if density
    scale=sqrt(db);
end
aux.abs_error_bound=zeros(size(E));
aux.error_bound_kind='floating_point_estimate';

% Map each column-major bath entry to its transposed position
if projected&&~isempty(R)
    labels=reshape(1:db^2,db,db).';
    S=sparse(1:db^2,labels(:),1,db^2,db^2);
end

% At zero elapsed time no control is applied, matching the reference signal
for n=1:numel(parameters.times)

    % Propagate and detect the current observation time
    rho=rho0;
    previous=0;
    swapped=false;
    state_error=0;
    if parameters.times(n)>0

        % Process the intervals that precede refocusing
        for j=1:numel(fractions)

            % Apply the next free interval and physical rotation
            segment=generator;
            if projected&&swapped

                % Exchange the projected generators
                segment=generator([2 1 3]);
                if ~isempty(R)
                    segment{3}=S*conj(R)*S';
                end

            end
            duration=(fractions(j)-previous)*parameters.times(n);
            [rho,estimate]=cce_evolution(spin_system,segment,[],rho,duration,1,'final');
            state_error=state_error+estimate;

            % A branch swap is exact; a two-sided density rotation incurs roundoff
            if projected

                % Exchange the branch labels
                swapped=~swapped;

            else

                % Rotate the retained density
                state_error=state_error+16*(dc*db)^3*eps*norm(rho,'fro');
                rho=reshape(rho,dc*db,dc*db);
                rho=rotation*rho*rotation';
                if strcmp(spin_system.bas.formalism,'zeeman-liouv')
                    rho=rho(:);
                end

            end
            previous=fractions(j);

        end

    end

    % Complete the final free interval
    segment=generator;
    if projected&&swapped

        % Select the generator after the pulse
        segment=generator([2 1 3]);
        if ~isempty(R)
            segment{3}=S*conj(R)*S';
        end

    end
    duration=(1-previous)*parameters.times(n);
    [rho,estimate]=cce_evolution(spin_system,segment,[],rho,duration,1,'final');
    aux.abs_error_bound(n,:)=(state_error+estimate)*scale;

    % Restore the detected spin-manifold coherence after an odd inversion count
    if projected&&swapped
        rho=reshape(reshape(rho,db,db)',db^2,1);
    end
    if density

        % Trace the bath out of the retained state
        rho=reshape(rho,dc*db,dc*db);
        observed=complex(zeros(dc));
        for a=1:dc

            % Trace over bath states for each observed-spin row
            for b=1:dc

                % Evaluate the reduced-density matrix element
                observed(a,b)=trace(rho((a-1)*db+(1:db),(b-1)*db+(1:db)));

            end

        end
        E(n,:)=reshape(observed,1,[]);
        continue

    end
    for k=1:numel(coil)

        % Evaluate the fixed physical receiver
        if isvector(rho)
            value=coil{k}'*rho;
        else
            value=trace(coil{k}'*rho);
        end
        if meta.normalized
            value=value/reference(k);
        end
        E(n,k)=value;

    end

end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~isstruct(spin_system)||~isfield(spin_system,'cce')||...
   ~isfield(spin_system.cce,'sites')||~isstruct(parameters)||...
   ~isfield(parameters,'times')||~isnumeric(parameters.times)||...
   ~isreal(parameters.times)||~isvector(parameters.times)||...
   any(~isfinite(parameters.times))||any(parameters.times<0)||any(diff(parameters.times)<0)
    error('hahn_echo:input','A native retained subsystem and increasing nonnegative times are required.');
end
if isfield(parameters,'pump')
    error('hahn_echo:sequence','Use bath_pumped_hahn for a bath pump.');
end
if isfield(parameters,'sequence')
    error('hahn_echo:sequence','Use finite_drive, refocusing_train, or this named experiment, not parameters.sequence.');
end
if ~(isnumeric(H)||iscell(H))||~isnumeric(R)||~isnumeric(K)
    error('hahn_echo:generators','Supply conventional or tagged projected generators.');
end
if isfield(parameters,'refocusing')
    pulse=parameters.refocusing;
    if ~isstruct(pulse)||~isscalar(pulse)||...
       ~isfield(pulse,'spins')||...
       ~xor(isfield(pulse,'operator'),all(isfield(pulse,{'axis','angle'})))||...
       ~xor(isfield(pulse,'fraction'),isfield(pulse,'time'))||...
       ~isempty(setdiff(fieldnames(pulse),{'spins','operator','axis','angle','fraction','time'}))
        error('hahn_echo:refocusing','Supply spins, operator, and either fraction or time for one ideal refocusing pulse.');
    end
    ids=pulse.spins;
    if ~isnumeric(ids)||~isreal(ids)||~isrow(ids)||isempty(ids)||...
       any(~ismember(ids,1:spin_system.comp.nspins))||numel(unique(ids))~=numel(ids)||...
       ~(isscalar(ids)||isequal(ids,parameters.observed))
        error('hahn_echo:operator_target','An operator pulse addresses the whole observed system or one physical site.');
    end
    d=prod(spin_system.comp.mults(ids));
    if isfield(pulse,'operator')&&(~isnumeric(pulse.operator)||~isequal(size(pulse.operator),[d d])||...
       any(~isfinite(pulse.operator),'all')||...
       norm(pulse.operator-pulse.operator','fro')>d*eps*max(1,norm(pulse.operator,'fro')))
        error('hahn_echo:refocusing','The integrated generator must be Hermitian.');
    end
    if isfield(pulse,'axis')
        axis=pulse.axis;
        if ischar(axis)&&ismember(axis,{'x','y','z'})
            axis=double('xyz'==axis);
        end
        if ~isnumeric(axis)||~isreal(axis)||~isequal(size(axis),[1 3])||...
           any(~isfinite(axis))||abs(norm(axis,2)-1)>3*eps||...
           ~isnumeric(pulse.angle)||~isreal(pulse.angle)||~isscalar(pulse.angle)||~isfinite(pulse.angle)
            error('hahn_echo:refocusing','Supply a unit Cartesian axis and finite real rotation angle.');
        end
    end
    if isfield(pulse,'fraction')
        position=pulse.fraction;
        upper=1;
    else
        position=pulse.time;
        upper=Inf;
    end
    if ~isnumeric(position)||~isreal(position)||~isscalar(position)||...
       ~isfinite(position)||position<0||position>upper
        error('hahn_echo:refocusing','Use a fraction in [0,1] or nonnegative time in seconds.');
    end
end
if isfield(parameters.cce,'propagator')&&...
   strcmp(parameters.cce.propagator,'expm')&&...
   (iscell(H)||~strcmp(spin_system.bas.formalism,'zeeman-hilb')||...
    any(R(:))||any(K(:)))
    error('hahn_echo:propagator','Direct segment exponentials require closed generalized Hilbert dynamics.');
end
if isfield(parameters,'output')&&strcmp(parameters.output,'density')&&iscell(H)
    error('hahn_echo:density','Projected blocks do not define an observed density.');
end
if ~isfield(spin_system.cce,'transition')
    error('hahn_echo:transition','An explicit transition is required for ideal refocusing.');
end
if isfield(parameters,'refocusing')&&strcmp(parameters.cce.meanfield,'static')&&...
   any(~ismember(parameters.refocusing.spins,spin_system.cce.ids))
    if isfield(parameters.refocusing,'operator')
        error('hahn_echo:exterior','Exterior pulses require time-dependent mean fields.');
    elseif iscell(H)||~strcmp(spin_system.bas.formalism,'zeeman-hilb')
        error('hahn_echo:exterior','Exterior rotations require generalized Hilbert dynamics.');
    end
end
end

