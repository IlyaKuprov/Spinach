% Shifted-echo 87Rb satellite-transition MAS with finite excitation,
% conversion, and central-transition inversion pulses.
% Pulse schedule and sample calibration: DOI 10.1016/j.jmro.2026.100218.
%
% talos@spindynamics.org

function stmas_rb87()

% System specification
sys.magnet=2*pi*304.47e6/spin('1H');
sys.isotopes={'87Rb'};
[gyro_ratio,mult]=spin(sys.isotopes{1});

% Parallel pool
sys.parallel={'processes',64};

% Zeeman interaction
inter.zeeman.scalar={4700e6*2*pi/(sys.magnet*gyro_ratio)};
inter.zeeman.matrix={diag([-250 -250 500])};

% Quadrupolar coupling
nuc_spin=(mult-1)/2;
cq_hz=4e6;
eta=0;
inter.coupling.matrix={eeqq2nqi(cq_hz,eta,nuc_spin,[0 0 0])};

% Basis set
bas.formalism='zeeman-liouv';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% MAS and powder grid
parameters.rate=50e3;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.max_rank=15;
parameters.grid='rep_2ang_400pts_sph';

% Rotor-synchronous sampling and echo delay
parameters.npoints=[256 512];
parameters.tau=parameters.npoints(2)/(2*parameters.rate);

% Observed spin and rotating frame
parameters.spins={'87Rb'};
parameters.offset=0;
parameters.rframes={{'87Rb',2}};

% Initial state and central-transition detection
parameters.rho0=state(spin_system,'Lz',1);
parameters.coil=coil_state(spin_system,'CT-',1);

% Pulse sequence amplitudes and durations
parameters.pulse_amp=2*pi*[100e3 100e3 10e3];
parameters.pulse_dur=[1.6 1.6 25]*1e-6;

% Signed Zeeman coefficient in Hz
nu_hz=spin_system.inter.basefrqs(1)/(2*pi);

% Report the signed second-order CT correction for the static powder limit
fprintf('CT second-order isotropic correction: %.4f Hz\n',...
        quad_iso_shift(nuc_spin,cq_hz,eta,nu_hz,0.5,-0.5));

% Simulate the complex echo in direct-by-indirect sample order
fid=singlerot(spin_system,@stmas,parameters,'labframe');

% Apodise both time dimensions
fid=apodisation(spin_system,fid,{{'sqcos'},{'sqcos'}});

% Fourier transform
spectrum=fftshift(fft2(fid));

% Frequency axes with their distinct spectral widths
parameters.sweep=parameters.rate*[9/17 1];
parameters.offset=[0 0];
parameters.axis_units='kHz';

% Plot the phase-insensitive shifted-echo spectrum
kfigure();
plot_2d(spin_system,abs(spectrum),parameters,...
        20,[0.05 0.5 0.05 0.5],2,256,6,'positive');

end


