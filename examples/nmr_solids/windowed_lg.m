% Windowed LG4 linewidths for a three-proton model. The phase train
% and alternating offsets follow Grenoble's SIMPSON wlg4.in, related
% to Halse et al., https://doi.org/10.1002/ijch.201300101.
%
% This is an RF and acquisition-window sweep, not a reproduction of a
% figure: only isotropic shifts are used, on a different powder grid and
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

% Isotropic proton chemical shifts in ppm
inter.zeeman.scalar={3.2,3.7,8.3};

% Dipolar couplings in Hz and their SIMPSON Euler angles in degrees
inter.coupling.matrix=cell(3);
dipoles=[-21339.63  -95.06  56.44   97.02;...
          -8360.57  -13.94  48.21   47.32;...
          -8939.13    2.45  52.36  -24.46];
pairs=[1 2; 1 3; 2 3];

% Convert the SIMPSON orientation to a Spinach coupling tensor
for n=1:3
    Q=euler2dcm(deg2rad(-fliplr(dipoles(n,2:4))));
    inter.coupling.matrix{pairs(n,1),pairs(n,2)}=dipoles(n,1)*...
                                                 Q*diag([-1 -1 2])*Q';
end

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Parallelisation of powder averaging
sys.parallel={'processes',2};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% MAS settings
parameters.spins={'1H'};
parameters.rate=10000;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.grid='leb_3ang_rank_5';
parameters.max_rank=4;

% Maximum step for midpoint integration
parameters.max_step=2e-6;

% Number of FID points
parameters.npoints=768;

% Initial state and receiver for the active channel
parameters.rho0=state(spin_system,'Lx',parameters.spins{1});
parameters.coil=coil_state(spin_system,'L+',parameters.spins{1});

% RF and acquisition-window sweep
rf_values=[80 100 120]*1e3;
windows=[3.8 4.6]*1e-6;

% Linewidth storage for the sweep
linewidth=zeros(numel(windows),numel(rf_values));

% Zero-filling length for the Fourier transform
nfft=8192;

% Measure linewidths for each acquisition window
for n=1:numel(windows)

    % Hold the acquisition window fixed while varying the RF
    parameters.window=windows(n);

    % Sweep the transverse RF amplitude
    for k=1:numel(rf_values)

        % Set the transverse RF amplitude
        parameters.rf=rf_values(k);

        % Acquire once per pair of full turns about the effective RF field
        fid=singlerot(spin_system,@wlg4,parameters,'nmr');

        % Fourier transform without apodisation
        spectrum=abs(fftshift(fft(fid,nfft)));

        % Bracket the half-height crossings on either side of the dominant peak
        [peak,centre]=max(spectrum);
        left=find(spectrum(1:centre)<peak/2,1,'last');
        right=centre-1+find(spectrum(centre:end)<peak/2,1,'first');

        % Require a crossing on each side
        if isempty(left)||isempty(right)
            error('dominant peak lacks two half-height crossings.');
        end

        % Interpolate the two half-height crossings of the dominant peak
        left=left+(peak/2-spectrum(left))/...
                  (spectrum(left+1)-spectrum(left));
        right=right-(peak/2-spectrum(right))/...
                    (spectrum(right-1)-spectrum(right));

        % A dwell spans two full turns about the effective field and a window
        dwell=2/(sqrt(1.5)*parameters.rf)+parameters.window;

        % Convert the width in bins to Hz using the acquisition dwell time
        linewidth(n,k)=(right-left)/(nfft*dwell);

    end

end

% Plot linewidths measured on the unscaled frequency axis against transverse RF
kfigure(); plot(rf_values/1e3,linewidth.','o-');
kxlabel('Transverse RF, kHz');
kylabel('Dominant peak magnitude FWHM, Hz'); kgrid;
klegend(compose('%.1f us acquisition window',windows*1e6));

end


