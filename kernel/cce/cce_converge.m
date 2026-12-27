% Test independent, explicit CCE convergence ladders. Syntax:
%
%   [answer,diagnostics]=cce_converge(spin_system,parameters,...
%                                     pulse_sequence,assumptions)
%
% Parameters:
%
%   spin_system                         - physical spin system for clexpn
%
%   parameters                          - baseline CCE settings for clexpn
%
%   parameters.sum_up                   - must be true for grid calculations
%                                         (default); node cells are unsupported
%
%   parameters.cce.convergence.ladders  - independent refinements, each with a
%                                         field ('cce.order', 'cce.bath_spins',
%                                         'bath_samples', or 'times') and a
%                                         cell row of values. Each time grid
%                                         must include every preceding time
%                                         exactly, without interpolation
%
%   parameters.cce.convergence.atol     - required scalar absolute observable
%                                         tolerance
%
%   parameters.cce.convergence.rtol     - required scalar relative observable
%                                         tolerance
%
%   parameters.cce.convergence.max_work - positive integer limit on complete
%                                         clexpn evaluations
%
%   parameters.cce.convergence.checks   - optional cell of explicit parameter
%                                         overrides for independent checks
%                                         against the baseline. Sampling
%                                         ladders require a held-out seed
%                                         check; structural sampling requires
%                                         explicit bath realisations
%
%   pulse_sequence                      - registered experiment function handle
%                                         for clexpn
%
%   assumptions                         - Spinach interaction assumption string
%
% Outputs:
%
%   answer      - unchanged numeric baseline
%
%   diagnostics - status ('converged', 'limit_reached', or 'not_converged'),
%                 original input_parameters, and convergence_report with
%                 comparisons, work usage, and acceptance metadata
%
% Note: Only one ladder changes at a time. Orders beyond the finite bath use
%       its full order. Convergence applies only to the requested finite
%       comparisons; the physical model is not changed.
%
% See also clexpn, cce_diagnostics.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cce_converge.m>

function [answer,diagnostics]=cce_converge(spin_system,parameters,pulse_sequence,assumptions)

% Reject shared checkpoints before evaluating any independent refinement
grumble(spin_system,parameters,pulse_sequence,assumptions);

% Evaluate the baseline without convergence control
control=parameters.cce.convergence;
baseline=parameters;
baseline.cce=rmfield(baseline.cce,'convergence');
[answer,diagnostics]=clexpn(spin_system,pulse_sequence,baseline,assumptions);
work=1;

% Audit the baseline and count the requested comparisons
audit=audit_result(spin_system,diagnostics);
capacity=sum(arrayfun(@(x) numel(x.values)-1,control.ladders));
if isfield(control,'checks')
    capacity=capacity+numel(control.checks);
end

% Allocate comparison records
report=repmat(struct('field','','step',0,'difference',Inf,'scaled_difference',Inf,...
                     'coverage',false,'numerical_error',Inf,'sampling_error',Inf,...
                     'passed',false),1,capacity);
recorded=0;
all_pass=audit.acceptable;
limited=false;

% Traverse the independent ladders
for k=1:numel(control.ladders)

    % Evaluate successive levels of this independent approximation ladder
    ladder=control.ladders(k);
    passed=true;
    for j=2:numel(ladder.values)

        % Stop before exceeding the evaluation budget
        if work>=control.max_work
            limited=true;
            break;
        end

        % Change exactly one declared approximation using common samples
        trial=baseline;
        pieces=strsplit(ladder.field,'.');
        trial=setfield(trial,pieces{:},ladder.values{j});
        if strcmp(ladder.field,'cce.order')
            trial.cce.order=min(trial.cce.order,numel(diagnostics.parameters.cce.bath_spins));
        end

        % Evaluate and audit the refined observable
        [current,details]=clexpn(spin_system,pulse_sequence,trial,assumptions);
        work=work+1;
        current_audit=audit_result(spin_system,details);

        % Record the comparison with the baseline
        entry=compare(answer,diagnostics,current,details,audit,current_audit,control,ladder.field,j);
        recorded=recorded+1;
        report(recorded)=entry;
        passed=passed&&entry.passed;

    end

    % Combine the ladder verdicts
    all_pass=all_pass&&passed;
    if limited
        break;
    end

end

% Assess held-out choices separately instead of reusing pilot samples
if isfield(control,'checks')&&~limited

    % Test each override against the same baseline
    for k=1:numel(control.checks)

        % Check the remaining evaluation budget
        if work>=control.max_work
            limited=true;
            break;
        end

        % Apply the requested overrides to a fresh baseline copy
        trial=baseline;
        override=control.checks{k};
        fields=fieldnames(override);
        for j=1:numel(fields)
            if strcmp(fields{j},'cce')
                controls=fieldnames(override.cce);
                for n=1:numel(controls)
                    trial.cce.(controls{n})=override.cce.(controls{n});
                end
            else
                trial.(fields{j})=override.(fields{j});
            end
        end

        % Evaluate and audit the held-out choice
        [current,details]=clexpn(spin_system,pulse_sequence,trial,assumptions);
        work=work+1;
        current_audit=audit_result(spin_system,details);

        % Record the independent comparison
        entry=compare(answer,diagnostics,current,details,audit,current_audit,control,'independent_check',k);
        recorded=recorded+1;
        report(recorded)=entry;
        all_pass=all_pass&&entry.passed;

    end

end

% Report resource exhaustion distinctly from a failed or accepted ladder
diagnostics.convergence='not_converged';
if limited, diagnostics.convergence='limit_reached';
elseif all_pass
    diagnostics.convergence='converged';
end

% Return the original parameters and comparison records
diagnostics.input_parameters=parameters;
diagnostics.convergence_report=struct('comparisons',report(1:recorded),'work',work,...
                                      'max_work',control.max_work,'complete_coverage',audit.complete_coverage,...
                                      'atol',control.atol,'rtol',control.rtol,...
                                      'scope','independent finite ladders around the unchanged baseline');

end

% Audit propagation records against the reduction actually returned
function audit=audit_result(spin_system,details)

% Gather the records of all positive-weight orientations
if isfield(details,'orientations')
    records=cellfun(@(node)node.raw,details.orientations,'UniformOutput',false);
    raw=[records{:}];
else
    raw=details.raw;
end

% Apply coverage, numerical, and physicality checks to the observable
audit=cce_diagnostics(spin_system,raw,details.reduction,details.parameters);

end

% Compare shared times without hiding missing coverage or numerical error
function entry=compare(previous,prior,current,details,audit,current_audit,control,field,step)

% Match the original time mesh and add both numerical error estimates
[shared,ia,ib]=intersect(prior.parameters.times,details.parameters.times,'stable');
coverage=numel(shared)==numel(prior.parameters.times)&&...
         audit.acceptable&&current_audit.acceptable;
if isempty(shared)||size(previous,2)~=size(current,2)

    % Mark comparisons without compatible data as unavailable
    difference=Inf;
    scaled=Inf;
    numerical=Inf;
    sampling=Inf;

else

    % Compute the observable difference and tolerance budget
    delta=abs(previous(ia,:)-current(ib,:));
    budget=control.atol+control.rtol*max(abs(previous(ia,:)),abs(current(ib,:)));

    % Collect numerical and sampling error estimates
    numerical=max(prior.reduction.abs_error_bound(ia,:)+details.reduction.abs_error_bound(ib,:),[],'all');
    sampling=max(prior.reduction.sampling_standard_error(ia,:)+...
                 details.reduction.sampling_standard_error(ib,:),...
                 [],'all','includemissing');

    % Scale the discrepancy including numerical error
    difference=max(delta,[],'all');
    total=delta+prior.reduction.abs_error_bound(ia,:)+details.reduction.abs_error_bound(ib,:);
    ratio=total./budget;
    ratio(total==0&budget==0)=0;
    scaled=max(ratio,[],'all');
    if any(~isfinite(delta),'all')||any(~isfinite(ratio),'all')
        scaled=Inf;
    end

end

% Assemble the comparison record
entry=struct('field',field,'step',step,'difference',difference,...
             'scaled_difference',scaled,'coverage',coverage,...
             'numerical_error',numerical,'sampling_error',sampling,...
             'passed',coverage&&scaled<=1);

end

% Require explicit independent ladders, tolerances, and a finite work cap
function grumble(spin_system,parameters,pulse_sequence,assumptions)
if ~isa(pulse_sequence,'function_handle')
    error('cce_converge:sequence','Supply an experiment function handle.');
end
if ~(ischar(assumptions)&&isrow(assumptions)&&~isempty(assumptions))&&...
   ~(iscell(assumptions)&&isrow(assumptions)&&~isempty(assumptions)&&ischar(assumptions{1}))
    error('cce_converge:assumptions','Supply explicit stock assume arguments.');
end
if isstruct(parameters)&&isfield(parameters,'checkpoint')
    error('cce_converge:checkpoint','Shared checkpoints are not convergence inputs.');
end
if ~isstruct(spin_system)||~isstruct(parameters)||~isfield(parameters,'cce')||...
   ~isfield(parameters.cce,'convergence')||~isstruct(parameters.cce.convergence)||...
   ~isscalar(parameters.cce.convergence)
    error('cce_converge:input','An explicit convergence structure is required.');
end
control=parameters.cce.convergence;
if ~all(isfield(control,{'ladders','atol','rtol','max_work'}))||...
   ~all(ismember(fieldnames(control),{'ladders','atol','rtol','max_work','checks'}))||...
   ~isstruct(control.ladders)||isempty(control.ladders)||...
   ~all(isfield(control.ladders,{'field','values'}))
    error('cce_converge:input','Explicit ladders, tolerances and max_work are required.');
end
for field={'atol','rtol','max_work'}
    value=control.(field{1});
    if ~isnumeric(value)||~isscalar(value)||~isreal(value)||~isfinite(value)||value<0
        error('cce_converge:input','Convergence budgets must be finite nonnegative scalars.');
    end
end
if control.atol+control.rtol==0||control.max_work<1||control.max_work~=fix(control.max_work)
    error('cce_converge:input','Nonzero tolerance and positive integer max_work required.');
end
if isfield(parameters.cce,'checkpoint')&&~isempty(parameters.cce.checkpoint)
    error('cce_converge:checkpoint','Run independent ladders without a shared checkpoint file.');
end
if numel(unique({control.ladders.field}))~=numel(control.ladders)
    error('cce_converge:input','Each approximation may have only one independent ladder.');
end
allowed={'cce.order','cce.bath_spins','bath_samples','times'};
for k=1:numel(control.ladders)
    ladder=control.ladders(k);
    if ~ischar(ladder.field)||~ismember(ladder.field,allowed)||...
       ~iscell(ladder.values)||numel(ladder.values)<2
        error('cce_converge:input','Each supported ladder needs at least two explicit values.');
    end
    if strcmp(ladder.field,'cce.order')&&...
       ~all(cellfun(@(value)isnumeric(value)&&isreal(value)&&isscalar(value)&&...
                    isfinite(value)&&value>=0&&value==fix(value),ladder.values))
        error('cce_converge:input','Order ladders require finite nonnegative integers.');
    end
    pieces=strsplit(ladder.field,'.');
    initial=parameters;
    for n=1:numel(pieces)
        if ~isstruct(initial)||~isfield(initial,pieces{n})
            error('cce_converge:baseline','A ladder field is absent from the baseline.');
        end
        initial=initial.(pieces{n});
    end
    if ~isequaln(initial,ladder.values{1})
        error('cce_converge:baseline','Every ladder must start at the supplied baseline.');
    end
    if strcmp(ladder.field,'times')
        for j=2:numel(ladder.values)
            if ~all(ismember(ladder.values{j-1},ladder.values{j}))
                error('cce_converge:coverage','Refined times must contain every preceding time.');
            end
        end
    end
end
if isfield(control,'checks')&&(~iscell(control.checks)||...
   ~all(cellfun(@(x) isstruct(x)&&isscalar(x),control.checks)))
    error('cce_converge:input','Independent checks must be a cell of parameter override structures.');
end
unsummed=isfield(parameters,'sum_up')&&isequal(parameters.sum_up,0);
if isfield(parameters,'grid')&&unsummed
    error('cce_converge:sum_up','Convergence requires a summed grid.');
end
if isfield(control,'checks')
    for k=1:numel(control.checks)
        check=control.checks{k};
        if isfield(parameters,'grid')||isfield(check,'grid')
            if (isfield(check,'sum_up')&&isequal(check.sum_up,0))||...
               (~isfield(check,'sum_up')&&unsummed)
                error('cce_converge:sum_up','Independent checks require a summed grid.');
            end
        end
    end
end
if any(strcmp({control.ladders.field},'bath_samples'))
    held_out=false;
    if isfield(control,'checks')
        for k=1:numel(control.checks)
            check=control.checks{k};
            held_out=held_out||(isfield(check,'bath_seed')&&...
                                check.bath_seed~=parameters.bath_seed);
        end
    end
    if ~held_out
        error('cce_converge:sampling','Sampling ladders require an independent seed check.');
    end
end
end

