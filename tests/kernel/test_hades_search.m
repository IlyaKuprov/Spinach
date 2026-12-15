% Test: optimcon/hades_search | Strict integer line search
% Check trial coordinates and the accepted multiple on three objectives. Syntax:
%
%       result=test_hades_search()
%
% Outputs:
%
%    result - registered test result
%
% talos@spindynamics.org

function result=test_hades_search()

% Preserve the caller's random stream across setup and sampling
state=rng;
restore_rng=onCleanup(@()rng(state));

% Register the regression
result=new_test_result('optimcon/hades_search','Strict integer line search',...
                       'Check trial coordinates and the accepted multiple on three objectives.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Use one search from the origin with no disjoint ensemble evaluations
control.max_iter=1;
spin_system=optimcon(spin_system,control);
rng(71,'twister');
step=control.hades_step/(1+1e-8);
trials=[6 3 1];
accepted=[6 2 0];

% Compare a ramp, a plateau after two steps, and a downhill first trial
for k=1:3

    % Resolve the two probes separately from the integer trial sequence
    points=zeros(1,9);
    calls=0;
    [x,data]=fmaxnewton(spin_system,@objective,0);
    assert(calls==3+trials(k)&&data.count.fx==calls);
    assert(points(1)==0&&points(2)==-points(3));
    assert(abs(points(2))==control.hades_sigma);
    assert(norm(points(4:calls)-step*(1:trials(k)),inf)<1e-13);
    assert(abs(x-step*accepted(k))<1e-13);

end

    % Keep the central difference slope at one for all three objectives
    function [traj,fid]=objective(point,~)

        % Record the trial and apply the selected objective
        calls=calls+1;
        points(calls)=point;
        traj=point;
        fid=point;
        if k==2
            fid=min(point,1.5*step);
        elseif (k==3)&&(point>control.hades_sigma)
            fid=-point;
        end

    end

end

