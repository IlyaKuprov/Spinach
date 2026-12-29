% Ensemble case catalogue for optimal control problems. Enumerates the
% Cartesian product of the state pairs or gate targets, the drifts,
% the control power levels, the resonance offsets, the phase cycle
% lines, and the distortion functions; then applies the ensemble
% correlation filters and the ensemble budget. Each catalogue row
% is one ensemble case to be simulated at each evaluation of the
% control sequence fidelity. Syntax:
%
%              [catalog,ens_sizes,case_weights]=ens_catalog(control)
%
% Parameters:
%
%    control    - control data structure produced by optimcon.m
%
% Outputs:
%
%    catalog    - [n_cases x 6] array of ensemble indices for the
%                 target (state pair or gate), drift generator, power
%                 level, offset combination, phase cycle line, and
%                 distortion function
%
%    ens_sizes  - [1 x 6] array of the ensemble dimension sizes the
%                 catalog was built from, in the same column order
%
%  case_weights - normalised [n_cases x 1] weights in catalogue order
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=ens_catalog.m>

function [catalog,ens_sizes,case_weights]=ens_catalog(control)

% Check consistency
grumble(control);

% Get offset ensemble size
off_ens_sizes=cellfun(@numel,control.offsets);
if ~isempty(off_ens_sizes)
    n_offset_vals=prod(off_ens_sizes);
else
    n_offset_vals=1;
end

% Extract ensemble grid dimensions
if isfield(control,'gate_targets')
    n_targets=numel(control.gate_targets);
else
    n_targets=numel(control.rho_init);
end

% Count the drift, power, phase-cycle, and distortion settings
n_ens_systems=control.ndrifts;
n_power_levls=numel(control.pwr_levels);
n_phase_specs=size(control.phase_cycle,1);
n_distortions=size(control.distortion,1);

% Record the grid dimensions
ens_sizes=[n_targets n_ens_systems n_power_levls...
           n_offset_vals n_phase_specs n_distortions];

% Create a catalogue of the ensemble
catalog=(1:n_targets)';
catalog=[kron(ones(n_ens_systems,1),catalog) kron((1:n_ens_systems)',ones(size(catalog,1),1))];
catalog=[kron(ones(n_power_levls,1),catalog) kron((1:n_power_levls)',ones(size(catalog,1),1))];
catalog=[kron(ones(n_offset_vals,1),catalog) kron((1:n_offset_vals)',ones(size(catalog,1),1))];
catalog=[kron(ones(n_phase_specs,1),catalog) kron((1:n_phase_specs)',ones(size(catalog,1),1))];

% Match drift and distortion without forming unavailable pairs, or enumerate all
if ismember('dist_drift',control.ens_corrs)
    catalog=sortrows([catalog catalog(:,2)],6);
else
    catalog=[kron(ones(n_distortions,1),catalog) kron((1:n_distortions)',ones(size(catalog,1),1))];
end

% Ensemble correlation: own state pair or gate target for each member
if ismember('rho_ens',control.ens_corrs)
    catalog=catalog(:,2:end);
    catalog=unique(catalog,'rows','stable');
    catalog=[(1:size(catalog,1))' catalog];
end

% Ensemble correlation: own state pair or gate target for each drift
if ismember('rho_drift',control.ens_corrs)
    catalog(catalog(:,1)~=catalog(:,2),:)=[];
end

% Ensemble correlation: own control power for each drift
if ismember('power_drift',control.ens_corrs)
    catalog(catalog(:,3)~=catalog(:,2),:)=[];
end

% Count the full ensemble size
n_cases=size(catalog,1);

% Convert fractional budget into sample count
ens_budget=control.budget;
if isfinite(ens_budget)&&(ens_budget<=1)
    ens_budget=round(n_cases*ens_budget);
    ens_budget=max(1,ens_budget);
end

% Apply ensemble budget
if ens_budget<n_cases

    % Stochastic selection is not a deterministic weighted quadrature
    if isfield(control,'drift_weights')
        error('Spinach:optimcon:weightedBudget',...
              'control.drift_weights requires a full ensemble budget.');
    end

    % Get RNG into a reproducible state
    rng_state=rng; rng(5318008,'twister');

    % Draw a random subset of the ensemble
    catalog=catalog(randperm(n_cases,ens_budget),:);

    % Release RNG
    rng(rng_state);

end

% Check the retained measure and compute its weights if requested
if isfield(control,'drift_weights')

    % Refuse unequal replication without a specified joint measure
    counts=accumarray(catalog(:,2),1,[control.ndrifts 1]);
    if any(counts~=counts(1))
        error('Spinach:optimcon:unequalDriftReplication',...
              'drift weights require equal retained case counts per drift.');
    end

    % Every drift occurs equally often, so its largest weight sets the scale
    scale=max(control.drift_weights);
    if isempty(catalog)||(scale==0)
        error('Spinach:optimcon:zeroDriftWeight',...
              'the retained ensemble must have positive total drift weight.');
    end

    % Scale before summation to avoid overflow for large finite weights
    if nargout>2

        % Allocate fractions in the accumulator precision of the weights
        case_weights=zeros(n_cases,1,'like',sum(control.drift_weights));
        case_weights(:)=control.drift_weights(catalog(:,2));
        case_weights=case_weights/max(case_weights);
        case_weights=case_weights/sum(case_weights);

    end

elseif nargout>2

    % Give equal weight to the retained members, including budgeted subsets
    n_cases=size(catalog,1);
    case_weights=ones(n_cases,1)/n_cases;

end

end

% Consistency enforcement
function grumble(control)
if ~isstruct(control)
    error('control must be a data structure produced by optimcon.m');
end
if ~all(isfield(control,{'ndrifts','pwr_levels','offsets',...
                         'phase_cycle','distortion','ens_corrs','budget'}))
    error('control must be a data structure produced by optimcon.m');
end
end

% The purpose of abstraction is not to be vague, but to create
% a new semantic level in which one can be absolutely precise.
%
% Edsger W. Dijkstra

