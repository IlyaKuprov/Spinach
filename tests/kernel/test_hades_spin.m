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
spin_system=optimcon(spin_system,control);
rng(71,'twister');
[x,data]=fmaxnewton(spin_system,@grape_xy,0);

% Compare with the unit spin rotation
result=test_true(result,'transfer',data.fx_sep_pen(1)>0.995,'near-unit transfer required');
result=test_close(result,'angle',data.fx_sep_pen(1),sin(x),1e-12,0,'one radian per unit input');

end


