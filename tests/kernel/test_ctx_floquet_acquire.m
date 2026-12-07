% Test: kernel/ctx_floquet_acquire | Floquet acquire path
% Tests the Floquet context with acquire(). Syntax:
%
%                    result=test_ctx_floquet_acquire()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test runs a tiny anisotropic one-spin MAS calculation through
% floquet() and checks the returned time-domain trace for basic physical
% and dimensional invariants. A separate sequence samples the
% isotropic spatial block of the preparation and detection vectors.
%
% ilya.kuprov@weizmann.ac.il

function result=test_ctx_floquet_acquire()

% Announce the test target
fprintf('TESTING: Floquet acquire path\n');

% State the Floquet-context target of the test
result=new_test_result('kernel/ctx_floquet_acquire',...
                       'Floquet acquire path',...
                       'floquet() must project states into Floquet space and run acquire().');

% Build a one-spin anisotropic Liouville-space system
sys.magnet=14.1;
sys.isotopes={'1H'};
inter.zeeman.eigs={[-2 -2 4]};
inter.zeeman.euler={[0 0 0]};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
bas.projections={+1};
spin_system=test_spin_system(sys,inter,bas);

% Set up a tiny Floquet acquisition
parameters.spins={'1H'};
parameters.rho0=state(spin_system,'L+','1H');
parameters.coil=state(spin_system,'L+','1H');
parameters.decouple={};
parameters.offset=0;
parameters.sweep=2000;
parameters.npoints=3;
parameters.rate=1000;
parameters.axis=[1 1 1];
parameters.max_rank=1;
parameters.grid='leb_2ang_rank_5';
parameters.serial=true;
parameters.verbose=0;

% Run the production Floquet context
fid=floquet(spin_system,@acquire,parameters,'nmr');

% Check the number of acquired points
result=test_close(result,'floquet FID length',numel(fid),parameters.npoints,0,0,...
                  'acquire() should return one point for each requested time sample');

% Check that the zero-time signal survives Floquet projection
fid_zero=parameters.coil'*parameters.rho0;
result=test_close(result,'floquet zero-time signal',fid(1),fid_zero,1e-12,1e-12,...
                  'Floquet-space projection must preserve the initial coil overlap');

% Check that the acquired trace is finite
result=test_true(result,'floquet finite FID',all(isfinite(fid(:))),...
                 'short Floquet propagation should not produce NaN or Inf values');

% Sample the isotropic spatial block before propagation
indices=parameters.max_rank*numel(parameters.rho0)+(1:numel(parameters.rho0));
probe=@(~,params,~,~,~)[params.rho0(indices); params.coil(indices)];
observed=floquet(spin_system,probe,parameters,'nmr');
result=test_close(result,'floquet projected mode',observed,...
                  [parameters.rho0; parameters.coil],1e-12,1e-12,...
                  'The isotropic mode must contain the complete initial and detection states.');

end


