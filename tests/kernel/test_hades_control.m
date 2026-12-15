% Test: optimcon/hades_control | Curvature feedback and step bounds
% Recover the adaptive scale from trials on known scalar quadratics. Syntax:
%
%       result=test_hades_control()
%
% Outputs:
%
%    result - registered test result
%
% talos@spindynamics.org

function result=test_hades_control()

% Preserve the caller's random stream across setup and sampling
state=rng;
restore_rng=onCleanup(@()rng(state));

% Register the regression
result=new_test_result('optimcon/hades_control','Curvature feedback and step bounds',...
                       'Recover the adaptive scale from trials on known scalar quadratics.');

% Prepare the one-spin control fixture
[spin_system,control]=hades_fixture();

% Construct a local quadratic with known slope and a rejecting exterior
control.hades_sigma=0.0005;
slope=2;
curvatures=[1 -0.001 -30 1];
lengths=[10 10 3 1];
budgets=[120 310 12 6];

% Rejected trials leave both the derivative and bias-corrected moments constant
for k=1:numel(budgets)

    % Measure every proposed displacement without reading optimiser state
    control.max_iter=budgets(k);
    control.hades_length=lengths(k);
    problem=optimcon(spin_system,control);
    rng(71,'twister');
    steps=zeros(1,budgets(k));
    trials=0;
    [x,data]=fmaxnewton(problem,@objective,0);
    assert(x==0&&data.count.iter==budgets(k)&&trials==budgets(k));

    % Recover alpha using the exact scalar bias-corrected ADAM moments
    observed=steps*(slope+1e-8)/slope;
    alpha=control.hades_step;
    ema=0;
    beta=0.1^(1/lengths(k));
    for n=1:budgets(k)

        % Calculate the reference controller using analytical curvature
        if mod(n-1,lengths(k))~=0

            % Smooth the curvature ratio, starting from its first value
            ratio=alpha*curvatures(k)/(slope+1e-8);
            if ema==0
                ema=ratio;
            else
                ema=beta*ema+(1-beta)*ratio;
            end

            % Adapt the step after one warm-up block
            if n>lengths(k)

                % Steer on concave curvature, shrink on convex curvature
                if ema<-1e-8
                    gain=min(log(1.2),max(-log(2),log(0.5/abs(ema))));
                    alpha=alpha*exp(0.1*gain);
                elseif ema>1e-8
                    alpha=0.95*alpha;
                end

                % Keep the step within its bounds
                alpha=min(100*control.hades_step,max(control.hades_step/100,alpha));

            end

        end
        assert(abs(observed(n)-alpha)<1e-10*alpha);

    end

    % Require both safeguards to be reached by their respective fixtures
    if k==1
        assert(alpha==control.hades_step/100);
    elseif k==2
        assert(alpha==100*control.hades_step);
    end

end

% Predict two complete six-trial blocks on a smooth quadratic of varying slope
control.hades_length=1;
control.max_iter=2;
problem=optimcon(spin_system,control);
first=6*control.hades_step*10/(10+1e-8);
gradient=10-first;
mean_grad=(0.1*10+gradient)/(1+0.1);
mean_square=(0.99*10^2+gradient^2)/(1+0.99);
expected=first+6*control.hades_step*mean_grad/(sqrt(mean_square)+1e-8);
[x,~]=fmaxnewton(problem,@(point,~)deal(point,10*point-point^2/2),0);
assert(abs(x-expected)<1e-10,'second block did not use both accumulated ADAM moments.');

    % Keep the quadratic exact on probes and strictly reject larger steps
    function [traj,fid]=objective(point,~)

        % Evaluate the probe or record the rejected trial
        traj=point;
        if abs(point)<=control.hades_sigma
            fid=slope*point+curvatures(k)*point^2/2;
        else
            fid=-abs(point);
            trials=trials+1;
            steps(trials)=point;
        end

    end

end

