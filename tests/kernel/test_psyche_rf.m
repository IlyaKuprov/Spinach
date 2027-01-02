% Test: kernel/psyche_rf | PSYCHE saltire calibration
% Two symmetric endpoints give identical X amplitudes on both grids.
% On resonance only their total area matters. Syntax:
%
%                    result=test_psyche_rf()
%
% Outputs:
%
%     result - regression test result with explanatory messages

function result=test_psyche_rf()

% Set up the regression
result=new_test_result('kernel/psyche_rf','PSYCHE saltire calibration',...
                       'Compare identical saltire pulses on both grids.');

% Build one resonant proton at the gradient origin
sys.magnet=9.4;
sys.isotopes={'1H'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);
Z=sparse(4,4);

% Prepare and detect the selected coherence pathway
parameters.spins={'1H'};
parameters.rho0=state(spin_system,'Lz',1);
parameters.coil=coil_state(spin_system,'L+',1);
parameters.npts=1;
parameters.dims=0.015;
parameters.diff=0;
parameters.g_amp=0.015;
parameters.npoints=[2 2];
parameters.timestep1=0.01;
parameters.timestep2=0.0002;
parameters.delta=0.0025;

% Sample only the common endpoints of a short sweep
parameters.beta=60;
parameters.duration=0.01;
parameters.bandwidth=80;
parameters.pulsenpoints=2;
parameters.smfactor=0;

% Change only the sampling convention
parameters.chirptype='saltire';
uniform=psyche(spin_system,parameters,Z,Z,Z,{Z,Z,Z},Z);
parameters.chirptype='saltire-adaptive';
adaptive=psyche(spin_system,parameters,Z,Z,Z,{Z,Z,Z},Z);

% Allow for propagation round-off
result=test_close(result,'Saltire grids',adaptive,uniform,sqrt(eps),0,...
                  'The same X rotation must give the same selected signal.');

% The final PSYCOSY quarter turn halves the detected coherence
parameters.gamp=parameters.g_amp;
parameters.sal_ang=parameters.beta;
parameters.sal_dur=parameters.duration;
parameters.sal_swp=parameters.bandwidth;
parameters.sal_smf=parameters.smfactor;
parameters.sal_npt=parameters.pulsenpoints;
parameters.sal_del=0.05;
parameters.sweep=3000;
parameters.tmix=0.07;
cosy=psycosy(spin_system,parameters,Z,Z,Z,{Z,Z,Z},Z);
result=test_close(result,'PSYCOSY saltire',cosy,uniform/2,sqrt(eps),0,...
                  'The same saltire calibration must apply to PSYCOSY.');

end

