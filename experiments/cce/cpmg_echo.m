% Ideal CPMG echo; nloops pi pulses at (2*k-1)/(2*nloops).
% Syntax:
%
%                 [E,aux]=cpmg_echo(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system - native retained subsystem from cce_subsystem
%
%    parameters  - experiment structure; times is a real vector of
%                  increasing nonnegative total durations in seconds
%
%    H,R,K       - conventional angular-frequency generators, or the
%                  projected branch pair in H
%
% The selected transition is required for ideal refocusing. rho0 or
% preparation sets the initial state; coil sets the receiver independently.
% normalized defaults to true and divides by the detected initial reference.
% nloops is the required positive integer number of ideal pi pulses.
% Ideal refocusing acts on the selected transition about x. Odd projected
% inversion counts restore the physical coherence before detection.
%
% Outputs:
%
%    E - complex signal array, with one row per requested time and one
%        column per receiver; dimensionless when normalised
%
%    aux.abs_error_bound - time-by-receiver floating-point propagation
%                          estimate, not a rigorous forward error bound
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cpmg_echo.m>

function [E,aux]=cpmg_echo(spin_system,parameters,H,R,K)

% Set the declared signal normalisation default
if ~isfield(parameters,'normalized')
    parameters.normalized=true;
end

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Prepare the density and receiver for the declared transition
[rho0,coil,reference,meta]=cce_observation(spin_system,parameters);
if ~iscell(coil)
    coil={coil};
end

% Allocate the signal and choose the propagation representation
projected=iscell(H);
E=complex(zeros(numel(parameters.times),numel(reference)));
scale=cellfun(@(x)norm(x,'fro'),coil(:).')./abs(meta.normalization_divisor);
aux.abs_error_bound=zeros(size(E));
aux.error_bound_kind='floating_point_estimate';
if projected
    generator=[H {R}];
else
    generator=H+1i*R+1i*K;
end

% Build ideal observed-spin transition pulses without a global bath basis
obs_dim=spin_system.cce.observed_dimension;
bath_dim=spin_system.cce.bath_dimension;
alpha=spin_system.cce.transition.alpha;
beta=spin_system.cce.transition.beta;
rotation=eye(obs_dim)-alpha*alpha'-beta*beta'-1i*(alpha*beta'+beta*alpha');
rotation=kron(rotation,eye(bath_dim));
fractions=((1:parameters.nloops)-0.5)/parameters.nloops;

% At zero elapsed time no control is applied, matching the reference signal
for n=1:numel(parameters.times)

    % Start each time point from the same prepared density
    rho=rho0;
    previous=0;
    swapped=false;
    state_error=0;
    if parameters.times(n)>0

        % Apply the scheduled refocusing pulses
        for j=1:numel(fractions)

            % Evolve up to the next ideal inversion
            segment=generator;
            if projected&&swapped
                segment=generator([2 1 3]);
            end
            duration=(fractions(j)-previous)*parameters.times(n);
            [rho,estimate]=cce_evolution(spin_system,segment,[],rho,duration,1,'final');
            state_error=state_error+estimate;

            % Invert the transition or exchange its projected branches
            if projected
                swapped=~swapped;
            else
                rho=reshape(rho,obs_dim*bath_dim,obs_dim*bath_dim);
                rho=rotation*rho*rotation';
                if strcmp(spin_system.bas.formalism,'zeeman-liouv')
                    rho=rho(:);
                end
            end
            previous=fractions(j);

        end

    end

    % Propagate from the final pulse to the detection time
    segment=generator;
    if projected&&swapped
        segment=generator([2 1 3]);
    end
    duration=(1-previous)*parameters.times(n);
    [rho,estimate]=cce_evolution(spin_system,segment,[],rho,duration,1,'final');
    aux.abs_error_bound(n,:)=(state_error+estimate)*scale;

    % Restore the detected spin-manifold coherence after an odd inversion count
    if projected&&swapped
        rho=reshape(reshape(rho,bath_dim,bath_dim)',bath_dim^2,1);
    end

    % Detect and normalise each requested receiver
    for k=1:numel(coil)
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
    error('cpmg_echo:input',...
          'A native retained subsystem and increasing nonnegative times are required.');
end
if isfield(parameters,'sequence')
    error('cpmg_echo:sequence',...
          'Use finite_drive, refocusing_train, or this named experiment, not parameters.sequence.');
end
if isfield(parameters,'output')&&strcmp(parameters.output,'density')
    error('cpmg_echo:density','This experiment returns detected signal or observables.');
end
if isfield(parameters,'bath_jumps')&&~isempty(parameters.bath_jumps)
    error('cpmg_echo:dissipation','This experiment is closed-system only.');
end
if ~(isnumeric(H)||iscell(H))||~isnumeric(R)||~isnumeric(K)
    error('cpmg_echo:generators','Supply conventional or tagged projected generators.');
end
if ~isfield(parameters,'nloops')||~isscalar(parameters.nloops)||...
   parameters.nloops<1||parameters.nloops~=fix(parameters.nloops)
    error('cpmg_echo:nloops','nloops must be a positive integer.');
end
if ~isfield(spin_system.cce,'transition')
    error('cpmg_echo:transition',...
          'An explicit transition is required for ideal refocusing.');
end
end

