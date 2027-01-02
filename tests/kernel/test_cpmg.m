% Test: kernel/cpmg | Carr-Purcell and Meiboom-Gill echo phases
% Checks timing and signed echoes of an isolated resonant proton. Syntax:
%
%                    result=test_cpmg()
%
% Outputs:
%
%    result - regression test result with explanatory messages

function result=test_cpmg()

% Set up the regression
result=new_test_result('kernel/cpmg','Carr-Purcell and Meiboom-Gill echo phases',...
                       'Compare signed echoes in a fixed transverse receiver.');

% Build an isolated resonant proton
sys.magnet=9.4;
sys.isotopes={'1H'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Prepare longitudinal magnetisation and detect the excited component
parameters.rho0=state(spin_system,'Lz',1);
parameters.coil=coil_state(spin_system,'Ly',1);
parameters.pulse_op=operator(spin_system,'Lx',1);

% Sample two echoes without free evolution
parameters.spc_dim=1;
parameters.npoints=2;
parameters.nloops=2;
parameters.timestep=1e-5;
Z=sparse(4,4);

% Allow for round-off in the three pulse propagations
tol=sqrt(eps);

% Same-axis pulses invert the detected component
fid=cpmg(spin_system,parameters,Z,Z,Z);
result=test_close(result,'Carr-Purcell',fid([3 7])/fid(1),[-1 1],tol,0,...
                  'Each x refocusing pulse reverses the y magnetisation.');

% Use transverse relaxation as a clock across both refocusing pulses
rate=150;
R=-rate*operator(spin_system,'Lz',1)^2;
fid=cpmg(spin_system,parameters,Z,R,Z);
expected=[1 1 -1 -1 -1 -1 1 1 1 1].*exp(-rate*parameters.timestep*(0:9));
result=test_close(result,'Echo timing',fid/fid(1),expected,tol,0,...
                  'Sample once per dwell, after any pulse at that time.');

% Orthogonal pulses preserve the detected component
parameters.refocus_op=operator(spin_system,'Ly',1);
fid=cpmg(spin_system,parameters,Z,Z,Z);
result=test_close(result,'Meiboom-Gill',fid([3 7])/fid(1),[1 1],tol,0,...
                  'Each y refocusing pulse preserves the y magnetisation.');

end

