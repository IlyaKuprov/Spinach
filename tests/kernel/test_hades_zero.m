% Test: optimcon/hades_zero | Zero-budget HADES evaluation
% Check shape, diagnostics, and the untouched random stream. Syntax:
%
%       result=test_hades_zero()
%
% Outputs:
%
%    result - registered test result
%
% talos@spindynamics.org

function result=test_hades_zero()

% Preserve the caller's random stream across setup and sampling
state=rng;
restore_rng=onCleanup(@()rng(state));

% Register the regression
result=new_test_result('optimcon/hades_zero','Zero-budget HADES evaluation',...
                       'Check shape, diagnostics, and the untouched random stream.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Omit all training parameters and request an asymmetric pulse shape
control=rmfield(control,{'hades_sigma','hades_step','hades_length'});
control.max_iter=0;
control.pulse_dt=[1 1];
control.pwr_levels=[1 2 3];
control.ens_weights=@(c)c(:,3);
spin_system=optimcon(spin_system,control);
rng(71,'twister');
before=rng;
guess=[2 -3];
calls=0;

% The single call must use the complete catalogue and the original shape
[x,data]=fmaxnewton(spin_system,@objective,guess);
assert(isequal(x,guess)&&isequal(data.x_shape,size(guess)));
assert(isequal(rng,before)&&data.count.iter==0&&calls==1&&data.count.fx==1);
assert(data.count.gfx==0&&data.count.hfx==0&&data.count.rfo==0);
assert(isequal(data.fx_sep_pen,[-1 13])&&isequal(data.traj_data,guess));

    % Encode the waveform independently in the split score and trajectory
    function [traj,fid]=objective(point,system)

        % Verify the unchanged initial point and encode its score
        assert(nargout==2&&isequal(point,guess));
        assert(isequal(system.control.ens_weights,system.control.catalog(:,3)));
        calls=calls+1;
        traj=point;
        fid=[sum(point) sum(point.^2)];

    end

end

