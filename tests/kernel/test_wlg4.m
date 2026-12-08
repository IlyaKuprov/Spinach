% Test: kernel/wlg4 | Windowed LG4 acquisition
% Tests the windowed LG4 sequence under the single-rotor context. Syntax:
%
%                          result=test_wlg4()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test runs a tiny anisotropic one-spin MAS calculation through
% singlerot() in Hilbert space. Both LG4 pulse pairs are sampled, and
% a quarter-turn receiver phase must exchange the two quadratures.
%
% talos@spindynamics.org

function result=test_wlg4()

% Announce the test target
fprintf('TESTING: Windowed LG4 acquisition\n');

% State the windowed LG4 target of the test
result=new_test_result('kernel/wlg4','Windowed LG4 acquisition',...
                       'both pulse pairs sampled, coil conjugated.');

% Build a one-spin anisotropic Hilbert-space system
sys.magnet=14.1;
sys.isotopes={'1H'};
inter.zeeman.eigs={[-2 -2 4]};
inter.zeeman.euler={[0 0 0]};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Set up a tiny MAS experiment
parameters.spins={'1H'};
parameters.rho0=state(spin_system,'Lx','1H');
parameters.coil=coil_state(spin_system,'L+','1H');
parameters.npoints=3;
parameters.rate=1000;
parameters.axis=[1 1 1];
parameters.max_rank=1;
parameters.grid='single_crystal';
parameters.serial=true;
parameters.verbose=0;

% Set the LG4 transverse RF amplitude, window, and maximum integration step
parameters.rf=100e3;
parameters.window=4.6e-6;
parameters.max_step=2e-6;

% Check that sampling both pulse pairs yields a finite transverse signal
fid=singlerot(spin_system,@wlg4,parameters,'nmr');
result=test_true(result,'windowed LG4 FID',...
                 isequal(size(fid),[1 parameters.npoints])&&...
                 all(isfinite(fid))&&(norm(fid)>0),...
                 'each free window must yield a finite transverse sample');

% A quarter-turn receiver phase exactly exchanges the two quadratures
parameters.coil=1i*parameters.coil;
rotated_fid=singlerot(spin_system,@wlg4,parameters,'nmr');
result=test_close(result,'windowed LG4 receiver phase',rotated_fid,...
                  -1i*fid,0,0,'the overlap conjugates the receiver phase');

end


