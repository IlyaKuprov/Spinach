% Test: optimcon/hades_cache | Accepted centre and diagnostics after rejection
% Distinguish the cached centre from rejected trial coordinates. Syntax:
%
%       result=test_hades_cache()
%
% Outputs:
%
%    result - registered test result
%
% talos@spindynamics.org

function result=test_hades_cache()

% Preserve the caller's random stream across setup and sampling
state=rng;
restore_rng=onCleanup(@()rng(state));

% Register the regression
result=new_test_result('optimcon/hades_cache','Accepted centre and diagnostics after rejection',...
                       'Distinguish the cached centre from rejected trial coordinates.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Two steps share the same quadratic objective without a refresh
control.max_iter=2;
spin_system=optimcon(spin_system,control);
spin_system.sys.output=1;
rng(71,'twister');
targets=[0.08 0.29];

% Arrange either a downhill first trial or a downhill extension
for k=1:2

    % Compare the second probe pair with the analytically accepted centre
    points=zeros(1,20);
    calls=0;
    callback=@objective;
    [transcript,x,data]=evalc('fmaxnewton(spin_system,callback,0)');
    first_step=control.hades_step*2*targets(k)/(2*targets(k)+1e-8);
    centre=(k==2)*first_step;
    idx=4+k;
    assert(abs(points(4)-first_step)<1e-13);
    assert(abs((points(idx)+points(idx+1))/2-centre)<1e-13);
    assert(abs(abs(points(idx)-centre)-control.hades_sigma)<1e-13);

    % The reported second curvature must use the accepted central score
    row=regexp(transcript,'(?m)\]\s+2[ \t]+([+\-\d.eE \t]+)$','tokens','once');
    assert(~isempty(row));
    columns=sscanf(row{1},'%f');
    assert(abs(columns(end)+2)<1e-11);

    % Terminal diagnostics must match a fresh evaluation at the returned point
    score=@(z)-(z-targets(k)).^2;
    assert(data.count.fx==calls&&data.count.iter==2);
    [traj,fid]=callback(x,spin_system);
    assert(isequal(data.fx_sep_pen,fid)&&isequal(data.traj_data,traj));
    assert(score(x)>=score(centre));

end

    % Return separate point-dependent penalty and trajectory markers
    function [traj,fid]=objective(point,~)

        % Record the objective call and its trajectory
        calls=calls+1;
        points(calls)=point;
        traj=[point point^2];
        penalty=point^2;
        fid=[penalty-(point-targets(k))^2 penalty];

    end

end

