% Simultaneous fitting of multiple 51V MAS NMR spectra with
% respect to the chemical shielding anisotropy and quadrupole
% coupling tensor parameters.
%
% Calculation time: hours, much faster with a GPU.
%
% m.carravetta@soton.ac.uk
% ilya.kuprov@weizmann.ac.il

function vfit_4sim_ik()

% Load and filter the data
s29=load('v12_29_dec15.spc'); s29=sgolayfilt(s29,3,51);
s31=load('v12_31_dec15.spc'); s31=sgolayfilt(s31,3,51);
s33=load('v12_33_dec15.spc'); s33=sgolayfilt(s33,3,51);
s35=load('v12_35_dec15.spc'); s35=sgolayfilt(s35,3,51);

% Set spectral ranges
kstart     = 6200;
kend_a     = 10000;
kend_b     = kstart+4096-1;
sp_range   = kstart:kend_a;
myrangeb   = kstart:kend_b;

% Preprocess the spectra
A35=s35(myrangeb,1);
A33=s33(myrangeb,1);
A31=s31(myrangeb,1);
A29=s29(myrangeb,1);
S35=s35(sp_range,2)/max(s35(sp_range,2));
S33=s33(sp_range,2)/max(s33(sp_range,2));
S31=s31(sp_range,2)/max(s31(sp_range,2));
S29=s29(sp_range,2)/max(s29(sp_range,2));

% Set the initial guess
guess=[-668 1010 0.85 78 103 174 1.21 0.35];

% Set optimiser options
options=optimset('Display','iter','MaxIter',5000,'MaxFunEvals',Inf);

% Get a figure going
kfigure(); scale_figure([1.75 1.50]);

% Run the optimisation
objective=@(x)errfun(A35,A33,A31,A29,S35,S33,S31,S29,x);
params=fminsearch(objective,guess,options);

% Redraw the accepted fit rather than the last trial
objective(params);

end

% Least squares error function
function err=errfun(A35,A33,A31,A29,S35,S33,S31,S29,params)

% Display the parameters
disp(params);

% Silence Spinach
sys.output='hush';
sys.disable={'hygiene'};
sys.enable={'zte'};

% sys.enable={'zte','gpu'};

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
nrpointsb=numel(A35);
freq=ppm2hz([A35 A33 A31 A29],sys.magnet,'51V');
offset=freq(nrpointsb/2+1,:);
span=freq(end,:)-freq(1,:);
swhz=nrpointsb*span(1)/(nrpointsb-1);

% Parameters
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.max_rank=30;
parameters.grid='rep_2ang_200pts_sph';
parameters.sweep=swhz;
parameters.npoints=nrpointsb;
parameters.zerofill=nrpointsb;
parameters.spins={'51V'};
parameters.decouple={};
parameters.axis_units='ppm';
parameters.invert_axis=1;
parameters.rho0=state(spin_system,'L+','51V');
parameters.coil=coil_state(spin_system,'L+','51V');

% Simulation A
parameters.offset=offset(1);
parameters.rate=41000;
fida=singlerot(spin_system,@acquire,parameters,'nmr');
fida=apodisation(spin_system,fida,{{'gauss',lw}});
sim_speca=fftshift(fft(fida, parameters.zerofill));
sim_speca=sim_speca/max(abs(sim_speca));

% Simulation B
parameters.offset=offset(2);
parameters.sweep=nrpointsb*span(2)/(nrpointsb-1);
parameters.rate=38500;
fidb=singlerot(spin_system,@acquire,parameters,'nmr');
fidb=apodisation(spin_system,fidb,{{'gauss',lw}});
sim_specb=fftshift(fft(fidb,parameters.zerofill));
sim_specb=sim_specb/max(abs(sim_specb));

% Simulation C
parameters.offset=offset(3);
parameters.sweep=nrpointsb*span(3)/(nrpointsb-1);
parameters.rate=36000;
fidc=singlerot(spin_system,@acquire,parameters,'nmr');
fidc=apodisation(spin_system,fidc,{{'gauss',lw}});
sim_specc=fftshift(fft(fidc,parameters.zerofill));
sim_specc=sim_specc/max(abs(sim_specc));

% Simulation D
parameters.offset=offset(4);
parameters.sweep=nrpointsb*span(4)/(nrpointsb-1);
parameters.rate=34000;
fidd=singlerot(spin_system,@acquire,parameters,'nmr');
fidd=apodisation(spin_system,fidd,{{'gauss',lw}});
sim_specd=fftshift(fft(fidd,parameters.zerofill));
sim_specd=sim_specd/max(abs(sim_specd));

% Plotting over the measured interval only
bins=1:numel(S35);
subplot(2,2,1); plot(A35(bins),real(S35),'ro','MarkerSize',1);
hold on; plot(A35(bins),real(sim_speca(bins))); axis tight;
set(gca,'XDir','reverse'); ktitle('41 kHz MAS');
kgrid; kxlabel('chemical shift, ppm'); hold off;
subplot(2,2,2); plot(A33(bins),real(S33),'ro','MarkerSize',1);
hold on; plot(A33(bins),real(sim_specb(bins))); axis tight;
set(gca,'XDir','reverse'); ktitle('38.5 kHz MAS');
kgrid; kxlabel('chemical shift, ppm'); hold off;
subplot(2,2,3); plot(A31(bins),real(S31),'ro','MarkerSize',1);
hold on; plot(A31(bins),real(sim_specc(bins))); axis tight;
set(gca,'XDir','reverse'); ktitle('36 kHz MAS');
kgrid; kxlabel('chemical shift, ppm'); hold off;
subplot(2,2,4); plot(A29(bins),real(S29),'ro','MarkerSize',1);
hold on; plot(A29(bins),real(sim_specd(bins))); axis tight;
set(gca,'XDir','reverse'); ktitle('34 kHz MAS');
kgrid; kxlabel('chemical shift, ppm'); hold off; drawnow();

% Error functional
err=norm(real(S35)-real(sim_speca(bins)),2)^2+...
    norm(real(S33)-real(sim_specb(bins)),2)^2+...
    norm(real(S31)-real(sim_specc(bins)),2)^2+...
    norm(real(S29)-real(sim_specd(bins)),2)^2;

end

