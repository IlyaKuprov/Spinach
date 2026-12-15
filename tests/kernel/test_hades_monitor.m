% Test: optimcon/hades_monitor | Fixed-set convergence and current waveform
% Separate training progress from the fixed-set running maximum. Syntax:
%
%       result=test_hades_monitor()
%
% Outputs:
%
%    result - registered test result
%
% talos@spindynamics.org

function result=test_hades_monitor()

% Preserve the caller's random stream across setup and sampling
state=rng;
restore_rng=onCleanup(@()rng(state));

% Register the regression
result=new_test_result('optimcon/hades_monitor','Fixed-set convergence and current waveform',...
                       'Separate training progress from the fixed-set running maximum.');

% Prepare the one-spin control fixture
[spin_system,control]=hades_fixture();

% Give training and monitoring disjoint physical support
control.hades_length=1;
control.max_iter=103;
control.pwr_levels=[1 2 3];
control.hades_groups=@(c)double(c(:,3)==1);
control.hades_check=@(c)c(:,3)==2;
spin_system=optimcon(spin_system,control);
rng(71,'twister');
advance=6*control.hades_step/(1+1e-8);

% Compare peaked, flat, and still-rising fixed monitors
for k=1:3

    % Verify the first permitted stopping iteration and the returned point
    checks=0;
    [x,data]=fmaxnewton(spin_system,@objective,0);
    iterations=[100 control.max_iter control.max_iter];
    assert(data.count.iter==iterations(k)&&checks==1+iterations(k),...
           'monitor stopped at the wrong block boundary.');
    assert(abs(x-iterations(k)*advance)<1e-11*abs(x));
    assert(data.traj_data==x);
    expected=(x+(k==3)*x-(k==1)*(x-advance)^2)/3;
    assert(abs(data.fx_sep_pen-expected)<1e-12*max(1,abs(expected)));

end

    % Weight the linear training, independent monitor, and spectator case
    function [traj,fid]=objective(point,system)

        % Compute the ensemble score and check the monitor points
        w=system.control.ens_weights;
        powers=system.control.catalog(:,3);
        if nnz(w)==1&&w(powers==2)>0
            checks=checks+1;
            assert(abs(point-(checks-1)*advance)<1e-11*max(1,abs(point)));
        end
        scores=[point;(k==3)*point-(k==1)*(point-advance)^2;0];
        fid=dot(w,scores(powers))/sum(w);
        traj=point;

    end

end

