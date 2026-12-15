% One value-only HADES iteration, Algorithm 1 of Lindale, Sarkar, and
% Reif, arXiv:2612.01801. Syntax:
%
%   [x,data,search,exitflag]=hades_iter(spin_system,objective,x,...
%                                       frozen,data,search)
%
% Parameters:
%
%   spin_system - HADES problem compiled by optimcon()
%   objective   - [traj,components]=objective(waveform,spin_system),
%                 repeatable on the same live ensemble weights; the
%                 first component minus the remaining sum is maximised
%   x, frozen   - finite real floating-point column and logical freeze mask
%   data        - evaluator diagnostics, with count.iter advanced by one
%   search      - empty scalar struct initially, then the previous search
%
% Outputs:
%
%   x, data     - accepted point and its diagnostics; at exit the data
%                 refers to the original weighted ensemble
%   search      - moments, controller, batch cache, and monitor history
%   exitflag    - 3 on monitor convergence, otherwise zero
%
% Unlike the SPINFORGE driver, the initial step is explicit, not 1%
% of the seed norm; the relative 100-fold step limits are retained.
% Spinach normalises by active mass, does not project trial amplitudes,
% and stops at the first tie rather than accepting a tied extension.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=hades_iter.m>

function [x,data,search,exitflag]=hades_iter(spin_system,objective,x,...
                                             frozen,data,search)

% Check consistency
grumble(spin_system,objective,x,frozen,data,search);

% Keep probe and line-search evaluations off the diagnostic plots
control=spin_system.control;
quiet=spin_system;
quiet.control.plotting={};

% Get the iteration number and reset the exit flag
k=data.count.iter;
exitflag=0;

% Initialise the search state at the first iteration
if k==1

    % Free coordinates and ADAM moments
    search.free=find(~frozen);
    search.m=zeros(size(x));
    search.v=zeros(size(x));

    % Step controller
    search.alpha=control.hades_step;
    search.r_ema=0;

    % Training groups and the fixed monitor set
    search.groups=unique(control.hades_groups((control.hades_groups>0)&(control.ens_weights>0)));
    search.check=control.ens_weights.*control.hades_check;

    % Monitor history and the wall clock
    search.best=zeros(1,1+floor(control.max_iter/control.hades_length));
    search.timer=tic;

end

% Decide whether the training batch changes at this iteration
refresh=(mod(k-1,control.hades_length)==0);

% Draw a new batch and score the accepted point on it
if refresh
    group=search.groups(randi(numel(search.groups)));
    search.weights=control.ens_weights.*(control.hades_groups==group);
    [data,search.fx]=sample(quiet,objective,x,data,search.weights);
end

% Establish the check-set baseline without replacing the batch diagnostics
if k==1

    % Reuse the batch score when the two supports coincide
    if isequal(search.weights,search.check)
        check_fx=search.fx;
    else
        [checked,check_fx]=sample(quiet,objective,x,data,search.check);
        data.count=checked.count;
    end

    % Start the monitor history
    search.best(1)=check_fx;
    check_report(spin_system,0,check_fx,check_fx,search.timer);

end

% Draw an isotropic unit direction on a random subset of free coordinates
n_probe=max(1,round(control.hades_fraction*numel(search.free)));
subset=search.free(randperm(numel(search.free),n_probe));
probe=zeros(size(x));
while ~any(probe)
    probe(subset)=randn(n_probe,1);
end
probe=probe/norm(probe,2);

% Score both sides of the accepted point on the same batch
sigma=control.hades_sigma;
[trial,plus_fx]=sample(quiet,objective,x+sigma*probe,data,search.weights);
[trial,minus_fx]=sample(quiet,objective,x-sigma*probe,trial,search.weights);
data.count=trial.count;

% First and second directional derivatives
gd=(plus_fx-minus_fx)/(2*sigma);
hd=(plus_fx-2*search.fx+minus_fx)/sigma^2;
if ~all(isfinite([gd hd]))
    error('nonfinite HADES directional differences, check the objective and probe displacement.');
end

% Accumulate the projected-gradient moments
b1=control.hades_beta1;
b2=control.hades_beta2;
grad=gd*probe;
search.m=b1*search.m+(1-b1)*grad;
search.v=b2*search.v+(1-b2)*grad.^2;

% Correct the bias of both moments
m_hat=search.m/(1-b1^k);
v_sqrt=sqrt(search.v/(1-b2^k));
if any(~isfinite(v_sqrt))
    error('nonfinite HADES second moment.');
end

% Track the signed step-scale proxy except at a batch boundary
if ~refresh

    % Equation 5 uses the norm, not its square
    ratio=search.alpha*hd/(norm(v_sqrt.*probe,2)+control.hades_eps);
    if ~isfinite(ratio)
        error('nonfinite HADES curvature ratio.');
    end

    % Smooth the ratio, starting from its first value
    if search.r_ema==0
        search.r_ema=ratio;
    else
        search.r_ema=b1*search.r_ema+(1-b1)*ratio;
    end

    % Adapt the step after one warm-up block
    if k>control.hades_length

        % Steer on concave curvature, shrink on convex curvature
        if search.r_ema<-control.hades_rmin
            change=log(control.hades_target/abs(search.r_ema));
            change=min(max(change,control.hades_log_bounds(1)),control.hades_log_bounds(2));
            search.alpha=search.alpha*exp(control.hades_rate*change);
        elseif search.r_ema>control.hades_rmin
            search.alpha=control.hades_shrink*search.alpha;
        end

        % Keep the step within its bounds
        bounds=control.hades_step*control.hades_step_bounds;
        search.alpha=min(max(search.alpha,bounds(1)),bounds(2));

    end

end

% Integer line search along the ADAM step
step=search.alpha*(m_hat./(v_sqrt+control.hades_eps));
origin=x;
accepted=0;
for b=1:control.hades_trials

    % Score the next integer multiple on the same batch
    candidate=origin+b*step;
    [trial,value]=sample(quiet,objective,candidate,data,search.weights);

    % Stop at the first multiple that does not improve
    if value<=search.fx
        data.count=trial.count;
        break
    end

    % Accept the improvement
    x=candidate;
    data=trial;
    search.fx=value;
    accepted=b;

end

% Plot only the accepted waveform on its training batch
panels=~isempty(setdiff(control.plotting,{'trajectory','time_by_slice'}));
if panels
    [data,search.fx]=sample(spin_system,objective,x,data,search.weights);
end

% Compare fixed-set scores only at completed blocks
scheduled=(mod(k,control.hades_length)==0);
if scheduled

    % Reuse a sample only when the check and batch weights coincide
    if isequal(search.weights,search.check)
        checked=data;
        check_fx=search.fx;
    else
        [checked,check_fx]=sample(quiet,objective,x,data,search.check);
        data.count=checked.count;
    end

    % Update the monitor history
    j=1+k/control.hades_length;
    search.best(j)=max(search.best(j-1),check_fx);
    check_report(spin_system,k,check_fx,search.best(j),search.timer);

    % Stop when the recent gain falls below a fraction of the total gain
    if j>control.hades_window

        % Gains over the whole run and over the recent window
        window=max(control.hades_window,floor(j/3));
        total=search.best(j)-search.best(1);
        recent=search.best(j)-search.best(j-window+1);

        % Convergence test
        if (total>0)&&(recent<control.hades_gain*total)
            exitflag=3;
        end

    end

end

% Record batch statistics without mislabelling a probe as the true gradient
report(spin_system,sprintf('%4d  %3d  %3d  %3d  %3d   %+9.6f    %+9.6f    %+9.6f    %.3g  %d  %+.3g  %+.3g',...
                           k,data.count.fx,data.count.gfx,data.count.hfx,data.count.rfo,...
                           data.fx_sep_pen(1),sum(data.fx_sep_pen(2:end)),search.fx,...
                           search.alpha,accepted,gd,hd));

% Return diagnostics at the paper's current point on the original weighted ensemble
if (k==control.max_iter)||(exitflag~=0)

    % Check whether the last evaluation already serves
    need_output=(~panels)&&(~isempty(control.plotting));
    if need_output||(~isequal(search.weights,control.ens_weights))

        % Reuse the monitor sample when it covers the full ensemble
        if scheduled&&isempty(control.plotting)&&isequal(search.check,control.ens_weights)
            data=checked;
        else
            [data,~]=sample(spin_system,objective,x,data,control.ens_weights);
        end

    end

end

end

% Evaluate a weighted objective without altering the compiled catalogue
function [data,value]=sample(spin_system,objective,x,data,weights)

% Set the support and guard the trial coordinates
spin_system.control.ens_weights=weights;
if any(~isfinite(x))
    error('nonfinite HADES evaluation point.');
end

% Require a meaningful score before comparing any trials
[data,value]=objeval(x,objective,data,spin_system);
if (~isscalar(value))||(~isreal(value))||(~isfinite(value))
    error('HADES requires finite real objective values.');
end

end

% Report scores that are comparable across training batches
function check_report(spin_system,iter,value,best,timer)

% Record the current and best scores against the same clock
report(spin_system,sprintf('HADES check: iter=%d current=%.12g best=%.12g elapsed=%.6f s',...
                           iter,value,best,toc(timer)));

end

% Consistency enforcement
function grumble(spin_system,objective,x,frozen,data,search)
if (~isfield(spin_system,'control'))||(~isequal(spin_system.control.method,'hades'))
    error('hades_iter requires a control problem compiled for HADES.');
end
if ~isa(objective,'function_handle')
    error('objective must be a function handle.');
end
if (~isfloat(x))||(~isreal(x))||(~iscolumn(x))||any(~isfinite(x))
    error('x must be a finite real floating-point column.');
end
if (~islogical(frozen))||(~isequal(size(frozen),size(x)))||all(frozen)
    error('frozen must be a matching logical column with a free coordinate.');
end
if (~isfield(data,'count'))||(~isfield(data.count,'iter'))||(data.count.iter<1)
    error('data must contain the current iteration count.');
end
if (~isstruct(search))||(~isscalar(search))
    error('search must be the scalar HADES iteration state.');
end
end

