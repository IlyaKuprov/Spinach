% Test: kernel/kill_spin_control | Optimal control after spin removal
% Checks that particle removal discards the old control problem. Syntax:
%
%                     result=test_kill_spin_control()
%
% Outputs:
%
%     result - regression test result
%
% A two-proton control problem cannot act on the four-dimensional
% Liouville space of the surviving proton.
%
% ilya.kuprov@weizmann.ac.il

function result=test_kill_spin_control()

% Announce the test
fprintf('TESTING: Optimal control after spin removal\n');
result=new_test_result('kernel/kill_spin_control','Optimal control after spin removal',...
                       'Compiled controls must not survive a change of spin system.');

% Build the two-proton Liouville space
sys.magnet=1;
sys.isotopes={'1H','1H'};
sys.output='hush';
sys.disable={'hygiene'};
sys.parallel={'processes',1};
bas.formalism='zeeman-liouv';
bas.approximation={'none'};
spin_system=basis(create(sys,struct()),bas);

% Compile a longitudinal-to-transverse transfer on the first proton
control.isotopes={'1H'};
control.channels=1;
control.operators={operator(spin_system,'Ly',1)};
control.rho_init={state(spin_system,'Lz',1)};
control.rho_targ={state(spin_system,'Lx',1)};
control.pwr_levels=1;
control.pulse_dt=[0.02 0.03];
control.drifts={{operator(spin_system,'Lz',1)}};
control.method='lbfgs';
control.max_iter=0;
control.penalties={'none'};
control.p_weights=0;
control.l_bound=-100;
control.u_bound=100;
control.plotting={};
spin_system=optimcon(spin_system,control);

% Even a spectator contributes to the dimensions of the control problem
reduced=kill_spin(spin_system,2);
result=test_true(result,'spectator removal',reduced.bas.nstates==4&&~isfield(reduced,'control'),...
                 'The one-proton basis must not retain the two-proton control problem.');

end

