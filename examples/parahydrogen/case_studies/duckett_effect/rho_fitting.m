% Fitting Simon's spectra, including distributions of spin
% correlations in the initial condition.
%
% ilya.kuprov@weizmann.ac.il

function rho_fitting()

% Load and preprocess NMR data - 103Rh NMR
rh_spec_phip=load('Fig_2A_spectrum.csv'); 
rh_axis_phip=rh_spec_phip(1:8:end,1); 
rh_spec_phip=rh_spec_phip(1:8:end,2);
baseline_idx=((rh_axis_phip>-100)&(rh_axis_phip<-50))|...
             ((rh_axis_phip>+50)&(rh_axis_phip<+100));
rh_spec_phip=rh_spec_phip-mean(rh_spec_phip(baseline_idx));
window_idx=(rh_axis_phip>-20)&(rh_axis_phip<20);
rh_axis_phip=rh_axis_phip(window_idx);
rh_spec_phip=rh_spec_phip(window_idx); 
rh_spec_phip=rh_spec_phip/max(abs(rh_spec_phip));

% Load and preprocess NMR data - 103Rh PHIP
rh_spec_sabre=load('Fig_2B_spectrum.csv'); 
rh_axis_sabre=rh_spec_sabre(1:8:end,1)+8457.5;
rh_spec_sabre=rh_spec_sabre(1:8:end,2);
baseline_idx=((rh_axis_sabre>-100)&(rh_axis_sabre<-50))|...
             ((rh_axis_sabre>+50)&(rh_axis_sabre<+100));
rh_spec_sabre=rh_spec_sabre-mean(rh_spec_sabre(baseline_idx));
window_idx=(rh_axis_sabre>-20)&(rh_axis_sabre<20);
rh_axis_sabre=rh_axis_sabre(window_idx);
rh_spec_sabre=rh_spec_sabre(window_idx);
rh_spec_sabre=rh_spec_sabre/max(abs(rh_spec_sabre));

% Load and preprocess NMR data - 31P PHIP
p_spec_phip=load('Fig_2E_spectrum.csv'); 
p_axis_sabre_a= p_spec_phip(:,1)-6.07; 
p_spec_phip=-p_spec_phip(:,2);
window_idx=(p_axis_sabre_a>-21.8)&(p_axis_sabre_a<-19.2);
p_axis_phip_a=p_axis_sabre_a(window_idx)+0.005;
p_spec_phip_a=p_spec_phip(window_idx);
p_spec_phip_a=p_spec_phip_a/max(abs(p_spec_phip_a));
window_idx=(p_axis_sabre_a>-6.8)&(p_axis_sabre_a<-5.2);
p_axis_phip_b=p_axis_sabre_a(window_idx)-0.01;
p_spec_phip_b=p_spec_phip(window_idx);
p_spec_phip_b=p_spec_phip_b/max(abs(p_spec_phip_b));

% Load and preprocess NMR data - 31P SABRE
p_spec_sabre_a=load('Fig_2Fa_spectrum.csv');
p_axis_sabre_a=p_spec_sabre_a(:,1); 
p_spec_sabre_a=p_spec_sabre_a(:,2);
window_idx=(p_axis_sabre_a>-21.8)&(p_axis_sabre_a<-19.2);
p_axis_sabre_a=p_axis_sabre_a(window_idx)-0.035;
p_spec_sabre_a=p_spec_sabre_a(window_idx);
p_spec_sabre_a=p_spec_sabre_a/max(abs(p_spec_sabre_a));

p_spec_sabre_b=load('Fig_2Fb_spectrum.csv');
p_axis_sabre_b=p_spec_sabre_b(:,1)-0.3; 
p_spec_sabre_b=p_spec_sabre_b(:,2);
window_idx=(p_axis_sabre_b>-6.8)&(p_axis_sabre_b<-5.2);
p_axis_sabre_b=p_axis_sabre_b(window_idx)-0.13;
p_spec_sabre_b=p_spec_sabre_b(window_idx);
p_spec_sabre_b=smoothdata(p_spec_sabre_b,'gaussian',100);
p_spec_sabre_b=p_spec_sabre_b/max(abs(p_spec_sabre_b));

% Load the initial guess
load('params.mat','params'); guess=params;

% Get the figure going
kfigure(); scale_figure([3.00 1.75]);

% Design a function handle
fighandle=@(x)errfun(rh_spec_phip,      rh_axis_phip,...
                     rh_spec_sabre,     rh_axis_sabre,...
                     p_spec_phip_a,     p_axis_phip_a,...
                     p_spec_phip_b,     p_axis_phip_b,...
                     p_spec_sabre_a,    p_axis_sabre_a,...
                     p_spec_sabre_b,    p_axis_sabre_b,x);

% Set optimiser options
options=optimoptions('fminunc','Display','iter','GradObj','off',...
                     'MaxIterations',10000,'FunctionTolerance',1e-12,...
                     'OptimalityTolerance',1e-12,'StepTolerance',1e-12,...
                     'MaxFunctionEvaluations',Inf,'UseParallel',true,...
                     'FinDiffType','central','DiffMinChange',1e-4,...
                     'HessianApproximation',{'lbfgs',5});

% Run the optimisation
answer=fminunc(fighandle,guess,options);

% Display the result
disp(answer);

end

% Least squares error function
function err=errfun(rh_spec_phip,      rh_axis_phip,...
                    rh_spec_sabre,     rh_axis_sabre,...
                    p_spec_phip_a,     p_axis_phip_a,...
                    p_spec_phip_b,     p_axis_phip_b,...
                    p_spec_sabre_a,    p_axis_sabre_a,...
                    p_spec_sabre_b,    p_axis_sabre_b,params)

% Silence console
sys.output='hush';
sys.disable={'hygiene'};

% Magnet induction 
sys.magnet=9.3993;

% Isotopes
sys.isotopes={'103Rh','31P','31P','31P','1H','1H'}; 

% Chemical shifts
inter.zeeman.scalar=cell(1,6);
inter.zeeman.scalar{1}=params(1);
inter.zeeman.scalar{2}=params(2);
inter.zeeman.scalar{3}=params(3);
inter.zeeman.scalar{4}=params(3);
inter.zeeman.scalar{5}= -9.45;
inter.zeeman.scalar{6}=-19.18;

% J-couplings (signs from DFT)
inter.coupling.scalar=cell(6);  
inter.coupling.scalar{1,2}=+params(4);
inter.coupling.scalar{1,3}=+params(5);
inter.coupling.scalar{1,4}=+params(5);
inter.coupling.scalar{1,5}=-params(6);
inter.coupling.scalar{1,6}=-params(7);
inter.coupling.scalar{2,3}=-params(8);
inter.coupling.scalar{2,4}=-params(8);
inter.coupling.scalar{2,5}=-params(9);
inter.coupling.scalar{2,6}=+params(10);
inter.coupling.scalar{3,5}=-params(11);
inter.coupling.scalar{3,6}=-params(12);
inter.coupling.scalar{4,5}=-params(11);
inter.coupling.scalar{4,6}=-params(12);

% Basis set and symmetry
bas.formalism='sphten-liouv';
bas.approximation={'none'};
bas.sym_spins={{[3 4]}};
bas.sym_group={{'S2'}};

% Spinach housekeeping 
spin_system=create(sys,inter); 
spin_system=basis(spin_system,bas);

% First Rh antiphase state set
A=partner_state(spin_system,{{'L+',1}},{{{'E','Lz'},[2 3 4 5 6]}});
rho0=sum(params(17:48)'.*cell2mat(A),2);

% Sequence parameters, Rh PHIP
parameters_rh_phip.spins={'103Rh'};
parameters_rh_phip.rho0=rho0;
parameters_rh_phip.coil=state(spin_system,'L+','103Rh');
parameters_rh_phip.decouple={};
parameters_rh_phip.offset=0;
parameters_rh_phip.sweep=500;
parameters_rh_phip.npoints=128;
parameters_rh_phip.zerofill=1024;
parameters_rh_phip.axis_units='ppm';
parameters_rh_phip.invert_axis=1;

% Second Rh antiphase state set
rho0=sum(params(49:80)'.*cell2mat(A),2);

% Sequence parameters, Rh SABRE
parameters_rh_sabre.spins={'103Rh'};
parameters_rh_sabre.rho0=rho0;
parameters_rh_sabre.coil=state(spin_system,'L+','103Rh');
parameters_rh_sabre.decouple={};
parameters_rh_sabre.offset=0;
parameters_rh_sabre.sweep=500;
parameters_rh_sabre.npoints=128;
parameters_rh_sabre.zerofill=1024;
parameters_rh_sabre.axis_units='ppm';
parameters_rh_sabre.invert_axis=1;

% First P antiphase state set
A=partner_state(spin_system,{{'L+',2}},{{{'E','Lz'},[1 3 4 5 6]}});
B=partner_state(spin_system,{{'L+',3},{'E',4}},{{{'E','Lz'},[1 2 5 6]}});
C=partner_state(spin_system,{{'E',3},{'L+',4}},{{{'E','Lz'},[1 2 5 6]}});
rho0=sum([params(81:112)' .*cell2mat(A) ...
          params(113:128)'.*cell2mat(B) ...
          params(113:128)'.*cell2mat(C)],2);

% Sequence parameters, P PHIP
parameters_p_phip.spins={'31P'};
parameters_p_phip.rho0=rho0;
parameters_p_phip.coil=state(spin_system,'L+','31P');
parameters_p_phip.decouple={};
parameters_p_phip.offset=-2300;
parameters_p_phip.sweep=3000;
parameters_p_phip.npoints=1024;
parameters_p_phip.zerofill=8196;
parameters_p_phip.axis_units='ppm';
parameters_p_phip.invert_axis=1;

% Second P antiphase state set
rho0=sum([params(129:160)'.*cell2mat(A) ...
          params(161:176)'.*cell2mat(B) ...
          params(161:176)'.*cell2mat(C)],2);

% Sequence parameters, P SABRE
parameters_p_sabre.spins={'31P'};
parameters_p_sabre.rho0=rho0;
parameters_p_sabre.coil=state(spin_system,'L+','31P');
parameters_p_sabre.decouple={};
parameters_p_sabre.offset=-2300;
parameters_p_sabre.sweep=3000;
parameters_p_sabre.npoints=1024;
parameters_p_sabre.zerofill=8196;
parameters_p_sabre.axis_units='ppm';
parameters_p_sabre.invert_axis=1;

% Simulation
fid_rh_phip=liquid(spin_system,@acquire,parameters_rh_phip,'nmr');
fid_rh_sabre=liquid(spin_system,@acquire,parameters_rh_sabre,'nmr');
fid_p_phip=liquid(spin_system,@acquire,parameters_p_phip,'nmr');
fid_p_sabre=liquid(spin_system,@acquire,parameters_p_sabre,'nmr');

% Apodisation and scaling
fid_rh_phip=apodisation(spin_system,fid_rh_phip,{{'gauss',params(13)}});
fid_rh_sabre=apodisation(spin_system,fid_rh_sabre,{{'gauss',params(14)}});
fid_p_phip=apodisation(spin_system,fid_p_phip,{{'gauss',params(15)}});
fid_p_sabre=apodisation(spin_system,fid_p_sabre,{{'gauss',params(16)}});

% Fourier transform
spec_theo_rh_phip=real(fftshift(fft(fid_rh_phip,parameters_rh_phip.zerofill)));
spec_theo_rh_sabre=real(fftshift(fft(fid_rh_sabre,parameters_rh_sabre.zerofill)));
spec_theo_p_phip=real(fftshift(fft(fid_p_phip,parameters_p_phip.zerofill)));
spec_theo_p_sabre=real(fftshift(fft(fid_p_sabre,parameters_p_sabre.zerofill)));

% Axis unification and interpolation: Rh PHIP
spec_theo_rh_phip=spec_theo_rh_phip(end:-1:1);
axis_theo_rh_phip=sweep2ticks(parameters_rh_phip.offset,...
                              parameters_rh_phip.sweep,...
                              parameters_rh_phip.zerofill);
axis_theo_rh_phip=-2*pi*1e6*axis_theo_rh_phip/spin_system.inter.basefrqs(1);
spec_theo_rh_phip=interp1(axis_theo_rh_phip,spec_theo_rh_phip,rh_axis_phip,'pchip'); 
axis_theo_rh_phip=rh_axis_phip;

% Axis unification and interpolation: Rh SABRE
spec_theo_rh_sabre=spec_theo_rh_sabre(end:-1:1);
axis_theo_rh_sabre=sweep2ticks(parameters_rh_sabre.offset,...
                               parameters_rh_sabre.sweep,...
                               parameters_rh_sabre.zerofill);
axis_theo_rh_sabre=-2*pi*1e6*axis_theo_rh_sabre/spin_system.inter.basefrqs(1);
spec_theo_rh_sabre=interp1(axis_theo_rh_sabre,spec_theo_rh_sabre,rh_axis_sabre,'pchip'); 
axis_theo_rh_sabre=rh_axis_sabre;

% Axis unification and interpolation: P PHIP
spec_theo_p_phip=spec_theo_p_phip(end:-1:1);
axis_theo_p_phip=sweep2ticks(parameters_p_phip.offset,...
                             parameters_p_phip.sweep,...
                             parameters_p_phip.zerofill);
axis_theo_p_phip=-2*pi*1e6*axis_theo_p_phip/spin_system.inter.basefrqs(2);
spec_theo_p_phip_a=interp1(axis_theo_p_phip,spec_theo_p_phip,p_axis_phip_a,'pchip'); 
axis_theo_p_phip_a=p_axis_phip_a;
spec_theo_p_phip_b=interp1(axis_theo_p_phip,spec_theo_p_phip,p_axis_phip_b,'pchip'); 
axis_theo_p_phip_b=p_axis_phip_b;

% Axis unification and interpolation: P SABRE
spec_theo_p_sabre=spec_theo_p_sabre(end:-1:1);
axis_theo_p_sabre=sweep2ticks(parameters_p_sabre.offset,...
                             parameters_p_sabre.sweep,...
                             parameters_p_sabre.zerofill);
axis_theo_p_sabre=-2*pi*1e6*axis_theo_p_sabre/spin_system.inter.basefrqs(2);
spec_theo_p_sabre_a=interp1(axis_theo_p_sabre,spec_theo_p_sabre,p_axis_sabre_a,'pchip'); 
axis_theo_p_sabre_a=p_axis_sabre_a;
spec_theo_p_sabre_b=interp1(axis_theo_p_sabre,spec_theo_p_sabre,p_axis_sabre_b,'pchip'); 
axis_theo_p_sabre_b=p_axis_sabre_b;

% Plotting and saving
if ~isworkernode
    subplot(2,3,1); plot(rh_axis_phip,rh_spec_phip,'r.'); hold on;
                    plot(axis_theo_rh_phip,spec_theo_rh_phip,'b-');
    hold off; xlim tight; set(gca,'XDir','reverse'); 
    ylim padded; kxlabel('chemical shift, ppm'); kgrid;
    subplot(2,3,4); plot(rh_axis_sabre,rh_spec_sabre,'r.'); hold on;
                    plot(axis_theo_rh_sabre,spec_theo_rh_sabre,'b-');
    hold off; xlim tight; set(gca,'XDir','reverse'); 
    ylim padded; kxlabel('chemical shift, ppm'); kgrid;
    subplot(2,3,2); plot(p_axis_phip_a,p_spec_phip_a,'r.'); hold on;
                    plot(axis_theo_p_phip_a,spec_theo_p_phip_a,'b-');
    hold off; xlim tight; set(gca,'XDir','reverse');
    ylim padded; kxlabel('chemical shift, ppm'); kgrid;
    subplot(2,3,5); plot(p_axis_phip_b,p_spec_phip_b,'r.'); hold on;
                    plot(axis_theo_p_phip_b,spec_theo_p_phip_b,'b-');
    hold off; xlim tight; set(gca,'XDir','reverse'); 
    ylim padded; kxlabel('chemical shift, ppm'); kgrid;
    subplot(2,3,3); plot(p_axis_sabre_a,p_spec_sabre_a,'r.'); hold on;
                    plot(axis_theo_p_sabre_a,spec_theo_p_sabre_a,'b-');
    hold off; xlim tight; set(gca,'XDir','reverse'); 
    ylim padded; kxlabel('chemical shift, ppm'); kgrid;
    subplot(2,3,6); plot(p_axis_sabre_b,p_spec_sabre_b,'r.'); hold on;
                    plot(axis_theo_p_sabre_b,spec_theo_p_sabre_b,'b-');
    hold off; xlim tight; set(gca,'XDir','reverse'); 
    ylim padded; kxlabel('chemical shift, ppm'); kgrid;
    save('params.mat','params'); drawnow();
end

% Error functional
err=norm(rh_spec_phip-spec_theo_rh_phip)^2/numel(rh_spec_phip)+...
    norm(rh_spec_sabre-spec_theo_rh_sabre)^2/numel(rh_spec_sabre)+...
    norm(p_spec_phip_a-spec_theo_p_phip_a)^2/numel(p_spec_phip_a)+...
    norm(p_spec_phip_b-spec_theo_p_phip_b)^2/numel(p_spec_phip_b)+...
    norm(p_spec_sabre_a-spec_theo_p_sabre_a)^2/numel(p_spec_sabre_a)+...
    norm(p_spec_sabre_b-spec_theo_p_sabre_b)^2/numel(p_spec_sabre_b);

end

