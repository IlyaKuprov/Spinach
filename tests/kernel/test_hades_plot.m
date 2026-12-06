% Test: optimcon/hades_plot | Accepted-point plotting requests
% Logs panel requests without rendering and distinguishes a rejected extension from the accepted point. Syntax:
%
%    result=test_hades_plot()
%
% Outputs:
%
%    result - registered test result with numerical checks

function result=test_hades_plot()

% Preserve the caller's random stream
saved=rng;
restore=onCleanup(@()rng(saved));

% Register the regression
result=new_test_result('optimcon/hades_plot',...
                       'Accepted-point plotting requests',...
                       'Logs panel requests without rendering and distinguishes a rejected extension from the accepted point.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Request a real panel but replace propagation with a recording objective
control.plotting={'xy_controls'};
control.max_iter=1;
system=optimcon(spin_system,control);
points=[];
panels=false(1,0);
rng(71,'twister');
[x,data]=fmaxnewton(system,@record,0);

% The optimum lies at the first trial, not at the failed extension
result=test_true(result,'failed extension',any(points>1.5*x)&&x>0,'extension must be exercised');
result=test_true(result,'accepted panel',any(panels&points==x),'accepted point gets a panel');
result=test_true(result,'no probe panels',all(points(panels)==x|points(panels)==0),'only accepted points');
result=test_close(result,'callback count',numel(points),data.count.fx,0,0,'all calls recorded');

    % Record requests rather than opening a figure
    function [traj,f]=record(w,sys)

        % Mark waveform and requested panels
        points(end+1)=w;
        panels(end+1)=ismember('xy_controls',sys.control.plotting);
        traj=w;
        f=[-(w-0.25)^2 0];

    end

end


