% Test: optimcon/hades_spin | One-spin HADES transfer
% Checks the returned physical overlap against a rotation through the pulse angle. Syntax:
%
%    result=test_hades_spin()
%
% Outputs:
%
%    result - registered test result with numerical checks

function result=test_hades_spin()

% Preserve the caller's random stream
saved=rng;
restore=onCleanup(@()rng(saved));

% Register the regression
result=new_test_result('optimcon/hades_spin',...
                       'One-spin HADES transfer',...
                       'Checks the returned physical overlap against a rotation through the pulse angle.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Optimise from zero field
system=optimcon(spin_system,control);
rng(71,'twister');
[x,data]=fmaxnewton(system,@grape_xy,0);

% Compare with the unit spin rotation
result=test_true(result,'transfer',data.fx_sep_pen(1)>0.995,'near-unit transfer required');
result=test_close(result,'angle',data.fx_sep_pen(1),sin(x),1e-12,0,'one radian per unit input');

% Optimise on two training groups and score the final field on their weighted union
control.pwr_levels=[0.8 1.2];
control.ens_weights=@(c)2*c(:,3)-1;
control.hades_groups=@(c)c(:,3);
control.hades_length=1;
system=optimcon(spin_system,control);
visited=false(2,1);
rng(71,'twister');
[x,data]=fmaxnewton(system,@transfer,0);
expected=(sin(0.8*x)+3*sin(1.2*x))/4;
result=test_true(result,'training groups',all(visited),'each group must drive at least one real GRAPE call');
result=test_true(result,'weighted transfer',expected>0,'optimisation must move away from zero RF');
result=test_close(result,'weighted terminal score',data.fx_sep_pen(1),expected,1e-12,0,...
                  'the final overlap includes both groups with their original weights');

    % Evaluate the physical transfer and record single-group calls
    function [traj,fid]=transfer(point,problem)

        % Distinguish training samples from full-ensemble monitor calls
        active=problem.control.ens_weights>0;
        if nnz(active)==1

            visited(active)=true;

        end
        [traj,fid]=grape_xy(point,problem);

    end

end


