% Windowed LG4 linewidths for a three-proton model. The phase train
% and alternating offsets follow Grenoble's SIMPSON wlg4.in, related
% to Halse et al., https://doi.org/10.1002/ijch.201300101. This is an
% RF and acquisition-window sweep, not a reproduction of a figure:
% only isotropic shifts are used, on a different powder grid and
% without added line broadening or scaling of the frequency axis.
% Detection is at the end of each free window. The magnitude FWHM
% describes the dominant feature, not an isolated single-spin line.
%
% Calculation time: about four minutes with two local CPU workers.
%
% talos@spindynamics.org

function windowed_lg()

% Three-proton model at a 400 MHz proton frequency
sys.magnet=2*pi*400e6/spin('1H');
sys.isotopes={'1H','1H','1H'};
inter.zeeman.scalar={3.2,3.7,8.3};

% Dipolar couplings in Hz and their SIMPSON Euler angles in degrees
inter.coupling.matrix=cell(3);
dipoles=[-21339.63  -95.06  56.44   97.02;...
          -8360.57  -13.94  48.21   47.32;...
          -8939.13    2.45  52.36  -24.46];
pairs=[1 2; 1 3; 2 3];
for n=1:3

    % Convert the SIMPSON orientation to a Spinach coupling tensor
    Q=euler2dcm(deg2rad(-fliplr(dipoles(n,2:4))));
    inter.coupling.matrix{pairs(n,1),pairs(n,2)}=dipoles(n,1)*Q*diag([-1 -1 2])*Q';

end

% Basis and parallelisation
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
sys.parallel={'processes',2};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% MAS and midpoint integration settings
parameters.spins={'1H'};
parameters.rate=10000;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.grid='leb_3ang_rank_5';
parameters.max_rank=4;
parameters.max_step=2e-6;

% Initial state, receiver, and RF operators for the active channel
parameters.npoints=768;
parameters.rho0=state(spin_system,'Lx',parameters.spins{1});
parameters.coil=coil_state(spin_system,'L+',parameters.spins{1});
parameters.lx=operator(spin_system,'Lx',parameters.spins{1});
parameters.ly=operator(spin_system,'Ly',parameters.spins{1});
parameters.lz=operator(spin_system,'Lz',parameters.spins{1});

% RF and acquisition-window sweep
rf_values=[80 100 120]*1e3;
windows=[3.8 4.6]*1e-6;
linewidth=zeros(numel(windows),numel(rf_values));
nfft=8192;
for n=1:numel(windows)

    % Hold the acquisition window fixed while varying the RF
    parameters.window=windows(n);
    for k=1:numel(rf_values)

        % Acquire once per pair of full turns about the effective RF field
        parameters.rf=rf_values(k);
        parameters.pulse_time=1/(sqrt(1.5)*parameters.rf);
        dwell=2*parameters.pulse_time+parameters.window;
        fid=singlerot(spin_system,@lg_trace,parameters,'nmr');
        assert(all(isfinite(fid))&&norm(fid)>0,'No finite non-zero FID.');

        % Fourier transform without apodisation
        spectrum=abs(fftshift(fft(fid,nfft)));

        % Interpolate the two half-height crossings of the dominant peak
        [peak,centre]=max(spectrum);
        left=find(spectrum(1:centre)<peak/2,1,'last');
        right=centre-1+find(spectrum(centre:end)<peak/2,1,'first');
        assert(~isempty(left)&&~isempty(right),'Peak lacks two half-height crossings.');
        left=left+(peak/2-spectrum(left))/(spectrum(left+1)-spectrum(left));
        right=right-(peak/2-spectrum(right))/(spectrum(right-1)-spectrum(right));
        linewidth(n,k)=(right-left)/(nfft*dwell);

    end

end

% Report linewidth at the unscaled acquisition frequencies
kfigure(); plot(rf_values/1e3,linewidth.','o-');
kxlabel('Transverse RF, kHz');
kylabel('Dominant peak magnitude FWHM, Hz'); kgrid;
klegend(compose('%.1f us acquisition window',windows*1e6));

end

% Sample the alternating LG pairs and the free windows
function fid=lg_trace(spin_system,parameters,H,~,~)

% Prepare the Fourier interpolation of the native Hilbert rotor stack
shape=size(H{1});
samples=cellfun(@(ham) full(ham(:)),H,'UniformOutput',false);
coeffs=fftshift(fft([samples{:}],[],2),2)/numel(H);
rank=(numel(H)-1)/2;
harmonics=(-rank:rank).';

% Build the four LG generators and the RF-off window
phase=deg2rad([55 235 125 305]);
offset=[1 -1 1 -1]/sqrt(2);
drives=cell(1,5);
for n=1:4

    % Apply the Lee-Goldburg tilt at the specified transverse RF phase
    drives{n}=2*pi*parameters.rf*(cos(phase(n))*parameters.lx+...
                                 sin(phase(n))*parameters.ly+...
                                 offset(n)*parameters.lz);

end
drives{5}=0;

% Subdivide each event for midpoint propagation
times=[parameters.pulse_time parameters.pulse_time parameters.window];
slices=ceil(times/parameters.max_step);
dt=times./slices;
dwell=sum(times);

% Detect the end of each free window without rephasing the receiver
rho=parameters.rho0;
fid=complex(zeros(1,parameters.npoints));
for n=1:numel(fid)

    % Alternate the two LG pairs, each followed by a free window
    events=[2*mod(n-1,2)+(1:2) 5];
    elapsed=(n-1)*dwell;
    for s=1:numel(events)

        % Evolve with the rotor Hamiltonian at each slice midpoint
        for k=1:slices(s)

            % Interpolate at the native sense of rotor rotation
            tick=elapsed+(k-0.5)*dt(s);
            drift=reshape(coeffs*exp(-2i*pi*parameters.rate*tick*harmonics),shape);
            rho=step(spin_system,drift+drives{events(s)},rho,dt(s));

        end
        elapsed=elapsed+times(s);

    end

    % Read the complex Hilbert-space observable
    fid(n)=hdot(parameters.coil,rho)/shape(1);

end

end


