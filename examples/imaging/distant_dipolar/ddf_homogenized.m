% Solvent-referenced HOMOGENIZED spectroscopy in a linear static ramp:
% Vathyam, Lee, and Warren, Science 272, 92 (1996), DOI:
% 10.1126/science.272.5258.92. The ideal 90x-gradient-45x-echo(180x)
% sequence and the opposite indirect branches are described in Balla,
% University of Wuerzburg dissertation (2009), Fig. 3.1 and section 3.1.
%
%                    data=ddf_homogenized()
%
% Infinite bulk solvent, uniform 10 mm receiver along the ramp, complete
% grating periods across it. Water is a prescribed longitudinal field
% source after mixing; only dilute solute is detected. No diffusion,
% transverse feedback, solvent depletion, or finite RF/gradient pulses.
% The 8 Hz doublet has an unpulsed spin-half partner. The ramp runs in
% the yz plane at the magic angle to z; the correlation gradient is x.
% This geometry avoids a residual local field when the ramp winds faster
% than the encoding grating. Echo-centred direct acquisition, rotating
% frame, and fixed positive single-pulse amplitude units are used.
%
% Output: time axes (s), native FFT axes (Hz), complex single-pulse and
% 2D spectra for off/on/reversed ramps and two shift controls, isolated
% component absorptive linewidths (Hz), and half-pitches (m).
%
% talos@spindynamics.org

function data=ddf_homogenized()

% Set native indirect and direct bandwidths, both centred on solvent
data.t1=(0:1023)'/512;
data.t2=(0:255)/512;
data.f1=(-512:511)'/2;
data.f2=(-128:127)*2;

% Compare signed ramps (Hz/m), solvent offsets, and solute-only changes (Hz)
ramp=[0 2e4 -2e4 2e4 2e4];
common=[0 0 0 16 0];
solute=[120 120 120 120 136];
data.distance=[10 25 50 100 250 500 1000]*1e-6;
data.width=zeros(size(data.distance));
data.sq=complex(zeros(5,256));
data.spectrum=complex(zeros(1024,256,5));

% Set the solvent grating, hard mixing pulse, and receive aperture
parameters.t1=data.t1;
parameters.t2=data.t2;
parameters.tau_d=1;
parameters.beta=pi/4;
parameters.echo=0.02;
parameters.aperture=0.01;
parameters.linewidth=1;
parameters.distance=data.distance(1);

% Acquire and Fourier transform each doublet on its native grid
for c=1:numel(ramp)

    % Use the same receiver for the solvent-referenced and conventional spectra
    parameters.ramp=ramp(c);
    parameters.solvent=common(c);
    parameters.solute=solute(c)+[-4 4];
    [fid,sq]=homogenized(parameters);
    data.sq(c,:)=fftshift(fft(sq))/numel(sq);
    data.spectrum(:,:,c)=fftshift(fft2(fid))/numel(fid);

end

% At zero offset both branches have the same line shape with constant weights
parameters.t2=0;
parameters.solute=0;
parameters.solvent=0;
parameters.ramp=ramp(2);
for n=1:numel(data.distance)

    % Measure the isolated absorption linewidth at the echo centre
    parameters.distance=data.distance(n);
    line=homogenized(parameters);
    line(1)=line(1)/2;
    spectrum=real(fftshift(fft(line)));
    centre=find(data.f1==0);
    right=find(spectrum(centre:end)<spectrum(centre)/2,1)+centre-1;
    bins=[right-1 right];
    data.width(n)=2*interp1(spectrum(bins),data.f1(bins),spectrum(centre)/2);

end

% Present direct broadening, the resolved strong branch, and the distance sweep
if nargout==0

    % Compare on common intensity scales for the three ramp settings
    kfigure();
    tiledlayout(2,3);
    scale=max(abs(data.spectrum),[],'all');
    for c=1:3

        % Plot the direct control and solvent-referenced two-dimensional spectrum
        nexttile(c);
        plot(data.f2,abs(data.sq(c,:)));
        ylim([0 max(abs(data.sq),[],'all')]);
        kxlabel('Direct frequency, Hz');
        kylabel('SQ magnitude');
        ktitle(sprintf('Ramp: %g Hz / 10 mm',0.01*ramp(c)));
        nexttile(c+3);
        imagesc(data.f2,-data.f1,20*log10(abs(data.spectrum(:,:,c))/scale),[-60 0]);
        axis xy;
        ylim([106 134]);
        kxlabel('Direct frequency, Hz');
        kylabel('Solute minus solvent, Hz');

    end

    % Use one decibel scale relative to the strongest point in all spectra
    bar=colorbar();
    bar.Layout.Tile='east';
    bar.Label.String='Magnitude, dB';

    % Show finite-distance linewidths without imposing exact cancellation
    kfigure();
    semilogx(1e6*data.distance,data.width,'o-');
    kxlabel('Correlation distance, micrometres');
    kylabel('Component FWHM, Hz');

end

end


