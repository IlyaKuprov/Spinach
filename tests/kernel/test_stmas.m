% Test: kernel/stmas | Shifted-echo STMAS
% Tests shifted-echo STMAS time ordering, complex detection, and
% frequency calibration. The echo is checked against explicit spin-3/2 matrices
% and the axes against a reference tone. Syntax:
%
%                       result=test_stmas()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_stmas()

% Define the test
result=new_test_result('kernel/stmas','Shifted-echo STMAS',...
                       'the complex echo agrees with independently ordered finite pulses.');

% Zero-field 87Rb system
sys.magnet=0;
sys.isotopes={'87Rb'};

% Zero isotropic chemical shift
inter.zeeman.scalar={0};

% Basis set
bas.formalism='zeeman-liouv';
bas.approximation={'none'};

% Construct the native basis
spin_system=test_spin_system(sys,inter,bas);

% Sampling of a small complex echo with two nonzero indirect evolution times
parameters.rate=50e3;
parameters.spc_dim=1;
parameters.npoints=[2 8];

% Finite pulses and echo delay
parameters.pulse_dur=[1.6 1.6 25]*1e-6;
parameters.pulse_amp=2*pi*[100e3 100e3 10e3];
parameters.tau=80e-6;

% Native initial state and receiver
parameters.rho0=state(spin_system,'Lz',1);
parameters.coil=coil_state(spin_system,'CT-',1);

% Independent satellite, central, and direct evolution times
period=20e-6;
sat_times=[18.4 38.4]*1e-6;
ct_times=[96.3555555555556 114.1333333333333]*1e-6;
direct_times=(0:7)*period;

% Independent Hilbert spin operators
lz=diag([1.5 0.5 -0.5 -1.5]);
lp=diag([sqrt(3) 2 sqrt(3)],1);
lx=(lp+lp')/2;

% Distribute the longitudinal preparation over the four Zeeman levels
rho0=lz/size(lz,1);

% CT- receiver
receiver=zeros(4);
receiver(3,2)=1;

% Satellite and central transition masks
sat_support=logical(diag([1 0 1],1));
ct_support=logical(receiver');

% Compare a resolved quadrupole and its zero-interaction limit
for quad_hz=[2100 0]

    % Build the quadrupolar and Zeeman drift generator
    drift=2*pi*(4700*lz+quad_hz*(lz^2-(5/4)*eye(4)));
    H=hilb2liouv(drift,'comm');

    % Run the native pulse callback
    fid=stmas(spin_system,parameters,H,sparse(16,16),sparse(16,16));

    % Build finite pulse propagators in Hilbert space
    pulse=cell(1,3);
    for n=1:3
        pulse{n}=expm(-1i*(drift+parameters.pulse_amp(n)*lx)*...
                      parameters.pulse_dur(n));
    end

    % Calculate the two complex traces using entry selection in Hilbert space
    expected=complex(zeros(8,2));
    for n=1:2

        % Apply excitation and select the satellite coherences
        rho=(pulse{1}*rho0*pulse{1}').*sat_support;

        % Evolve the selected satellites and convert to central coherence
        free=expm(-1i*drift*sat_times(n));
        rho=(pulse{2}*free*rho*free'*pulse{2}').*ct_support;

        % Evolve the central coherence and apply inversion
        free=expm(-1i*drift*ct_times(n));
        rho=pulse{3}*free*rho*free'*pulse{3}';

        % Reference detection, including the sample immediately after inversion
        for k=1:8
            free=expm(-1i*drift*direct_times(k));
            expected(k,n)=trace(receiver'*free*rho*free');
        end

    end

    % Label the quadrupolar coupling used for these checks
    label=[num2str(quad_hz) ' Hz quadrupole'];

    % Bound the accumulated drift and RF phase along the longest echo
    free_time=max(sat_times+ct_times)+max(direct_times);
    max_phase=norm(H,1)*(free_time+sum(parameters.pulse_dur))+...
              2*norm(lx,1)*dot(abs(parameters.pulse_amp),parameters.pulse_dur);

    % The initial state and receiver norms bound each detected sample
    signal_scale=sqrt(numel(expected))*norm(rho0,'fro')*norm(receiver,'fro');

    % Allow for Liouville dot-product roundoff and diagonal drift rounding
    echo_tol=signal_scale*(size(H,1)*eps*(1+max_phase)+...
                           free_time*spin_system.tols.liouv_zero);

    % Check the reference signal amplitude
    result=test_true(result,[label ' finite signal'],...
                     norm(expected,'fro')>echo_tol,...
                     'the finite pulse reference must distinguish phase and amplitude');

    % Compare the complex time-domain echo
    result=test_close(result,[label ' complex echo'],fid,expected,echo_tol,0,...
                      'the two increments follow signed CT detection and the shifted echo clock');

    % The unnormalised two-dimensional FFT multiplies the norm by sqrt(N)
    spectrum_tol=sqrt(numel(expected))*echo_tol;

    % Compare the complex spectra after transforming both axes
    result=test_close(result,[label ' complex spectrum'],fftshift(fft2(fid)),...
                      fftshift(fft2(expected)),spectrum_tol,0,...
                      'Fourier processing preserves direct and indirect dimensions and complex phase');

end

% Calibrate the plotted axes with a negative indirect and positive direct tone
indirect_dwell=diff(sat_times)+diff(ct_times);
tone_hz=[-1/(6*indirect_dwell) 2/(8*period)];
phase=(0:7)'*period*tone_hz(2)+(0:5)*indirect_dwell*tone_hz(1);

% Take the magnitude of the calibration tone's Fourier transform
spectrum=abs(fftshift(fft2(exp(2*1i*pi*phase))));

% Frequency axes for the plotted spectrum
parameters.sweep=parameters.rate*[9/17 1];
parameters.offset=[0 0];
parameters.spins={'87Rb'};
parameters.axis_units='Hz';

% Obtain the plotted axes and spectrum with isolated test graphics
cleaner=test_graphics(); %#ok<NASGU>
[axis_f1,axis_f2,plotted]=plot_2d(spin_system,spectrum,parameters,...
                                  8,[0.1 0.5 0.1 0.5],2,256,6,'positive');

% Locate the spectral peak
[~,peak]=max(plotted(:));
[indirect_bin,direct_bin]=ind2sub(size(plotted),peak);

% Propagate the 1e-19 s CT clock resolution and FFT-axis roundoff into Hz
freq_tol=abs(tone_hz(1))*1e-19/indirect_dwell+norm(eps(parameters.sweep));

% Check both signed frequencies against the calibration tone
result=test_close(result,'signed spectral axes',...
                  [axis_f1(indirect_bin) axis_f2(direct_bin)],...
                  tone_hz,freq_tol,0,...
                  'plot_2d must label both signed tones in Hz at the actual dwells');

% Specify a negative first free-delay interval
parameters.pulse_dur=[30 20 25]*1e-6;

% Run the sequence and capture the timing error
try
    stmas(spin_system,parameters,H,sparse(16,16),sparse(16,16));
    refused=false;
catch err
    refused=contains(err.message,'negative first satellite free delay');
end

% Check rejection of the overlapping pulses
result=test_true(result,'impossible pulse timing',refused,...
                 'the first indirect increment cannot overlap excitation and conversion');

end

