% Select a static powder grid by comparing the simulated signal with
% a reference powder average. Syntax:
%
%        [grid,deviations]=powder_select(spin_system,pulse_sequence,...
%                                        parameters,assumptions)
%
% Parameters:
%
%    spin_system            - spin system prepared for powder()
%
%    pulse_sequence         - sequence handle for powder(), returning
%                             a non-empty finite floating-point signal
%                             of fixed size on the same axes
%
%    parameters             - sequence and context settings for powder()
%
%    parameters.grid        - reference grid name or grid structure
%
%    parameters.trial_grids - non-empty cell row of grid names or grid
%                             structures, in order of preference
%
%    parameters.grid_tol    - non-negative finite real floating-point row
%                             [absolute relative], in signal units and
%                             dimensionless units, respectively
%
%    parameters.sum_up      - must be true if supplied (default true)
%
%    assumptions            - assumption string for powder()
%
% Outputs:
%
%    grid       - first passing trial grid, as supplied, or [] if none
%                 meets the tolerance
%
%    deviations - row of maximum absolute signal differences from the
%                 reference, in signal units, for the grids tried
%
% Note: the limit is absolute+relative*max(abs(reference(:))). Use an
%       independently converged reference. Agreement applies only to
%       the observable and spin system tested, not an entire fit.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=powder_select.m>

function [grid,deviations]=powder_select(spin_system,pulse_sequence,...
                                         parameters,assumptions)

% Check consistency
grumble(spin_system,pulse_sequence,parameters,assumptions);

% Keep the selection settings out of the pulse sequence
trials=parameters.trial_grids;
tol=parameters.grid_tol;
parameters=rmfield(parameters,{'trial_grids','grid_tol'});

% Compute the reference signal once
reference=powder(spin_system,pulse_sequence,parameters,assumptions);
if ~isfloat(reference)||isempty(reference)||any(~isfinite(reference(:)))
    error('reference must be a non-empty finite floating-point array.');
end

% Scale the relative tolerance by the reference peak
peak=max(abs(reference(:)));
limit=tol(1)+tol(2)*peak;
if ~isfinite(limit)
    error('signal comparison limit is not finite.');
end

% Compare the complex signals in the requested order
grid=[];
deviations=zeros(size(trials),'like',peak);
for n=1:numel(trials)

    % Change only the spherical quadrature
    parameters.grid=trials{n};
    signal=powder(spin_system,pulse_sequence,parameters,assumptions);
    if ~isfloat(signal)||~isequal(size(signal),size(reference))||any(~isfinite(signal(:)))
        error('trial signal must be a finite floating-point array of the reference size.');
    end

    % Stop at the first acceptable grid
    deviations(n)=max(abs(signal(:)-reference(:)));
    if deviations(n)<=limit
        grid=trials{n};
        deviations=deviations(1:n);
        return
    end

end

end

% Consistency enforcement
function grumble(spin_system,pulse_sequence,parameters,assumptions)
if ~isstruct(spin_system)||~isscalar(spin_system)
    error('spin_system must be a scalar structure.');
end
if ~isa(pulse_sequence,'function_handle')
    error('pulse_sequence must be a function handle.');
end
if ~isstruct(parameters)||~isscalar(parameters)||~isfield(parameters,'grid')
    error('parameters must be a scalar structure with a reference grid.');
end
if ~isfield(parameters,'trial_grids')||~iscell(parameters.trial_grids)||...
   ~isrow(parameters.trial_grids)||isempty(parameters.trial_grids)
    error('parameters.trial_grids must be a non-empty cell row.');
end
if ~isfield(parameters,'grid_tol')||~isfloat(parameters.grid_tol)||...
   ~isreal(parameters.grid_tol)||~isequal(size(parameters.grid_tol),[1 2])||...
   any(~isfinite(parameters.grid_tol))||any(parameters.grid_tol<0)
    error('parameters.grid_tol must be a finite non-negative real floating-point pair [absolute relative].');
end
if isfield(parameters,'sum_up')&&~isequal(parameters.sum_up,1)
    error('Spinach:powder_select:sum','powder selection requires averaged signals.');
end
if ~ischar(assumptions)||~isrow(assumptions)
    error('assumptions must be a character row.');
end
end

