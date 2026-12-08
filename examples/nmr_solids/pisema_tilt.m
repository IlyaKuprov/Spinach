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

% Indirect time axis at two-pulse cycle boundaries
dwell=2*parameters.pulse_time;
time=(0:parameters.npoints-1)*dwell;

% Apply 20 Hz line broadening without reweighting the first sample
fids=fids.*exp(-pi*20*time);

% Fourier transform along the indirect time dimension
nfft=4096;
spectra=fftshift(fft(fids,nfft,2),2);

% Indirect frequency axis in Hz
freq=(-nfft/2:nfft/2-1)/(nfft*dwell);

% Plot the proton-detected indirect spectra
kfigure(); plot(freq/1e3,real(spectra).');
kxlabel('Indirect frequency, kHz');
kylabel('Real spectral amplitude'); kgrid;
klegend({'Tilted by 30 degrees','Aligned'});

end

% Sample the proton receiver between finite FSLG cycles
function fid=pisema_trace(spin_system,parameters,H,~,~)

% Prepare with an instantaneous nitrogen rotation about minus X
theta=pi/2-atan(sqrt(2));
nitrogen_x=operator(spin_system,'Lx','15N');
rho=step(spin_system,-nitrogen_x,parameters.rho0,theta);

% Spin operators for the FSLG drive
nitrogen_y=operator(spin_system,'Ly','15N');
nitrogen_z=operator(spin_system,'Lz','15N');
proton_x=operator(spin_system,'Lx','1H');

% Set the two RF amplitudes and the signed nitrogen offset
drive=2*pi*parameters.rf*(nitrogen_y+sqrt(1.5)*proton_x-...
                          nitrogen_z/sqrt(2));

% Reverse both RF phases and the nitrogen offset on the second segment
P=propagator(spin_system,H-drive,parameters.pulse_time)*...
  propagator(spin_system,H+drive,parameters.pulse_time);

% Allocate the time trace
fid=complex(zeros(1,parameters.npoints));

% Acquire before the first cycle
fid(1)=hdot(parameters.coil,rho);

% Advance one cycle and sample the proton receiver
for n=2:numel(fid)
    rho=P*rho*P';
    fid(n)=hdot(parameters.coil,rho);
end

end


