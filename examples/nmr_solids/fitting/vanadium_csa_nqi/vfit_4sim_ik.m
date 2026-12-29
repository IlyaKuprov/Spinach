% Simultaneous fitting of multiple 51V MAS NMR spectra with 
% respect to the chemical shielding anisotropy and quadrupole
% coupling tensor parameters.
%
% Requires the Signal Processing and Optimization Toolboxes.
%
% m.carravetta@soton.ac.uk
% ilya.kuprov@weizmann.ac.il

function vfit_4sim_ik()

% Load the four spectra in descending spinning rate order
rates=[41000 38500 36000 34000];
files={'v12_35_dec15.spc','v12_33_dec15.spc',...
       'v12_31_dec15.spc','v12_29_dec15.spc'};

% Keep the FFT calibration separate from the measured fitting interval
nfft=4096;
rows=6200:10000;
ppm=zeros(nfft,numel(rates));
data=zeros(numel(rows),numel(rates));
for n=1:numel(rates)

    % Smooth and normalise each experimental trace independently
    trace=sgolayfilt(load(files{n}),3,51);
    ppm(:,n)=trace(rows(1)+(0:nfft-1),1);
    data(:,n)=trace(rows,2)/max(trace(rows,2));

end

% Shift and CSA (ppm), asymmetry, Euler angles (degrees), Cq (MHz), etaQ
guess=[-668 1010 0.85 78 103 174 1.21 0.35];
lower=[-Inf 0 0 -Inf 0 -Inf 0 0];
upper=[ Inf Inf 1 Inf 180 Inf Inf 1];

% Fit only the measured samples and retain the accepted residual
options=optimoptions('lsqnonlin','Display','iter','TypicalX',abs(guess),...
                     'Algorithm','levenberg-marquardt','ScaleProblem','jacobian',...
                     'FiniteDifferenceType','central');
[params,resnorm,residual,exitflag]=lsqnonlin(@(x)errfun(ppm,data,rates,x),...
                                            guess,lower,upper,options);
if exitflag<=0
    error('the simultaneous fit did not converge.');
end
disp('Fitted parameters:'); disp(params);
disp('Sum of squared residuals:'); disp(resnorm);

% Display the accepted fit on the experimental axes in NMR convention
fitted=data+reshape(residual,size(data));
kfigure(); scale_figure([1.75 1.50]);
for n=1:numel(rates)

    % Overlay observed and fitted intensities on the same ppm scale
    subplot(2,2,n);
    axis_ppm=ppm(1:numel(rows),n);
    plot(axis_ppm,data(:,n),'k-',axis_ppm,fitted(:,n),'r-');
    set(gca,'XDir','reverse'); axis tight; kgrid;
    ktitle(sprintf('%g kHz MAS',rates(n)/1000));
    kxlabel('Chemical shift, ppm'); kylabel('Normalised intensity');
    klegend('Experiment','Fit','Location','best');

end

end

% Joint real-spectrum residual at all four spinning rates
function residual=errfun(ppm,data,rates,params)

% Keep the propagation space fixed during numerical differentiation
sys.output='hush';
sys.disable={'hygiene','trajlevel'};

% Absorb parameters
cs_iso=params(1);
cs_aniso=-params(2);
cs_eta=params(3);
csa_eul_a=(pi/180)*params(4);
csa_eul_b=(pi/180)*params(5);
csa_eul_c=(pi/180)*params(6);
qcc=params(7)*1.0e6;
qeta=params(8);
lw=13000.0;

% Spin system
sys.isotopes={'51V'};

% Magnet field
sys.magnet=14.1;

% Chemical shifts
csa_a=cs_iso-0.5*cs_aniso*(cs_eta+1.0);
csa_b=cs_iso+0.5*cs_aniso*(cs_eta-1.0);
csa_c=cs_iso+cs_aniso;
inter.zeeman.eigs={[csa_a csa_b csa_c]};
inter.zeeman.euler={[csa_eul_a csa_eul_b csa_eul_c]};

% Quadrupolar couplings
inter.coupling.matrix{1,1}=eeqq2nqi(qcc,qeta,3.5,[0 0 0]);

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};
bas.projections={+1};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Match the carrier and FFT spacing to each measured ppm axis
nfft=size(ppm,1);
freq=ppm2hz(ppm,sys.magnet,'51V');
offset=freq(nfft/2+1,:);
sweep=nfft*(freq(end,:)-freq(1,:))/(nfft-1);

% Retain the full acquisition length
parameters.npoints=nfft;

% Rotor and spin parameters
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.max_rank=30;
parameters.grid='rep_2ang_200pts_oct';
parameters.spins={'51V'};
parameters.decouple={};
parameters.rho0=state(spin_system,'L+','51V');
parameters.coil=coil_state(spin_system,'L+','51V');

% Simulate each spectrum on its own experimental frequency grid
residual=zeros(size(data));
for n=1:numel(rates)

    % Acquire, apodise and transform to the original FFT length
    parameters.rate=rates(n);
    parameters.offset=offset(n);
    parameters.sweep=sweep(n);
    fid=singlerot(spin_system,@acquire,parameters,'nmr');
    fid=apodisation(spin_system,fid,{{'gauss',lw}});
    spectrum=fftshift(fft(fid,nfft));

    % Compare the absorptive component over the measured interval
    spectrum=spectrum/max(abs(spectrum));
    residual(:,n)=real(spectrum(1:size(data,1)))-data(:,n);

end
residual=residual(:);

end

