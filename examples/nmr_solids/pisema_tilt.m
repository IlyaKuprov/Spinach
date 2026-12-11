% Static 15N-1H PISEMA with frequency-switched Lee-Goldburg pulses.
% Mote's aligned SIMPSON example is compared to a 30-degree tilt:
% https://github.com/kaustubhmote/pulseseq/blob/77a4feab77a8dd263eb5e1c223f8f6d6b3f40e59/simpson/oriented/pisema.tcl
% The preparation is ideal, and the proton signal is sampled between
% finite two-pulse cycles, with no free-evolution gap.
%
% talos@spindynamics.org

function pisema_tilt()

% Nitrogen-proton pair with a 10 kHz axial dipole
sys.magnet=2*pi*700e6/spin('1H');
sys.isotopes={'15N','1H'};

% Request a single parallel worker
sys.parallel={'processes',1};

% Zeeman and dipolar interactions
inter.zeeman.scalar={0 0};
inter.coupling.matrix={[] 1e4*diag([-1 -1 2]); [] []};

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Transmitter channels and offsets
parameters.spins=spin_system.comp.isotopes;
parameters.offset=[0 0];

% Two-pulse FSLG dwell settings and number of samples
parameters.rf=50e3;
parameters.pulse_time=sqrt(2/3)/parameters.rf;
parameters.npoints=2048;

% Preparation and detection
parameters.rho0=state(spin_system,'Lx','1H')-state(spin_system,'Ly','15N');
parameters.coil=coil_state(spin_system,'L+','1H');

% Change only the static crystal alignment
tilts=[pi/6 0];

% Allocate one trace per orientation
fids=complex(zeros(numel(tilts),parameters.npoints));

% Simulate at each crystal orientation
for n=1:numel(tilts)
    parameters.orientation=[0 tilts(n) 0];
    fids(n,:)=crystal(spin_system,@pisema_trace,parameters,'nmr');
end

% Time from the first to the last sampled cycle boundary
dwell=2*parameters.pulse_time;
acq_time=(parameters.npoints-1)*dwell;

% Apply 20 Hz line broadening without reweighting the first sample
fids=apodisation(spin_system,fids,{{},{'exp',pi*20*acq_time}},false);

% Fourier transform along the indirect time dimension
parameters.zerofill=4096;
spectra=fftshift(fft(fids,parameters.zerofill,2),2);

% Single proton receiver axis in kHz, increasing from left to right
parameters.spins={'1H'};
parameters.offset=0;
parameters.sweep=1/dwell;
parameters.axis_units='kHz';
parameters.invert_axis=false;

% Plot the proton-detected indirect spectra
kfigure(); plot_1d(spin_system,real(spectra).',parameters);
kxlabel('Indirect frequency, kHz');
kylabel('Real spectral amplitude');
klegend({'Tilted by 30 degrees','Aligned'});

end


