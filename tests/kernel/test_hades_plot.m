% Test: optimcon/hades_plot | Accepted-point plotting requests
% Checks accepted-point panel requests and the rendered histogram for active ensemble cases. Syntax:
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
                       'Checks accepted-point panel requests and the rendered histogram for active ensemble cases.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Request a real panel but replace propagation with a recording objective
control.plotting={'xy_controls'};
control.max_iter=2;
control.pwr_levels=[1 2];
control.hades_groups=@(c)double(c(:,3)==1);
system=optimcon(spin_system,control);
system.control.hades_trials=2;
points=[];
mass=[];
panels=false(1,0);
rng(71,'twister');
[x,data]=fmaxnewton(system,@record,0);

% The first iteration accepts two steps before the second approaches the peak
result=test_true(result,'failed extension',any(points>x)&&x>0.5,'extension must be exercised');
first=2*control.hades_step*1.5/(1.5+system.control.hades_eps);
result=test_close(result,'ordered panels',points(panels),[first x x],1e-12,0,'two training panels then full score');
result=test_close(result,'panel support',mass(panels),[1 1 2],0,0,'training support then full catalogue');
result=test_close(result,'callback count',numel(points),data.count.fx,0,0,'all calls recorded');

% Shield the caller's figure one from the diagnostic's explicit figure selection
previous=findall(groot,'Type','figure','Number',1);
set(previous,'IntegerHandle','off');
panel=figure(1);
cleaner=onCleanup(@()restore_figure(panel,previous));
set(panel,'Visible','off');

% A zero-only active histogram must exclude the unit-transfer drift
control.drifts={{sparse(2,2)},{(pi/2)*control.operators{1}}};
control.pwr_levels=1;
control=rmfield(control,'hades_groups');
control.plotting={'robustness'};
system=optimcon(spin_system,control);
transfers=double(system.control.catalog(:,2)==2);
for weights={[1;1],[1;0],[0;1]}

    % Compare the plotted ensemble and its active histogram with the exact rotations
    system.control.ens_weights=weights{1};
    active=transfers(weights{1}>0);
    [~,score]=grape_xy(0,system);
    bars=findobj(panel,'Type','histogram');
    result=test_close(result,'panel overlap',score(1),mean(active),1e-12,0,'mean of active transfers');
    result=test_close(result,'histogram data',sort(bars.Data(:)),sort(active),1e-12,0,'only active cases');

end

    % Record requests rather than opening a figure
    function [traj,f]=record(w,sys)

        % Mark waveform and requested panels
        points(end+1)=w;
        panels(end+1)=ismember('xy_controls',sys.control.plotting);
        mass(end+1)=nnz(sys.control.ens_weights);
        traj=w;
        f=[-(w-0.75)^2 0];

    end

end

% Restore the caller's numbered figure after removing the private plot
function restore_figure(panel,previous)

% Release figure number one before restoring the original handle policy
delete(panel);
set(previous,'IntegerHandle','on');

end


