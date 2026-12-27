% Test: kernel/press_2d | 2D PRESS refocusing angle
% Isolate the second pulse on resonance. A half turn reverses Lz,
% whereas a full turn restores it. Syntax:
%
%                  result=test_press_2d()
%
% Outputs:
%
%    result - registered test result structure

function result=test_press_2d()

% Use a single proton without drift or relaxation
result=new_test_result('kernel/press_2d','2D PRESS refocusing angle',...
                       'The supplied second pulse must invert longitudinal magnetisation.');
sys.magnet=3;
sys.isotopes={'1H'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Prepare and detect unit longitudinal magnetisation at the origin
Lz=state(spin_system,'Lz','1H');
parameters.spins={'1H'};
parameters.npts=[1 1];
parameters.rho0=Lz;
parameters.coil=Lz/(Lz'*Lz);
parameters.decouple={};
parameters.sweep=1000;
parameters.npoints=2;

% Suppress excitation and retain the calibrated 5 kHz refocusing pulse
parameters.ss_grad_amp=[25e-3 25e-3];
parameters.sp_grad_amp=5e-3;
parameters.sp_grad_dur=5e-4;
parameters.rf_phi={pi/2 pi/2};
parameters.rf_frq_list={0 0};
parameters.rf_amp_list={0 2*pi*5000};
parameters.rf_dur_list={50e-6 100e-6};
parameters.max_rank={3 3};

% At the origin both gradient operators vanish
Z=sparse(numel(Lz),numel(Lz));
fid=press_2d(spin_system,parameters,Z,Z,Z,{Z Z},Z);
result=test_close(result,'Longitudinal inversion',fid(1),-1,1e-10,0,...
                  'A resonant 5 kHz pulse lasting 100 microseconds rotates Lz by pi.');

end

