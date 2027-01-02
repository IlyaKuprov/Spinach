% Comparison of steady state 103Rh magnetisation pumped by
% parahydrogen in the presence and absence of cross-corre-
% lation terms in the relaxation superoperator.
%
% ilya.kuprov@weizmann.ac.il

function theo_eval_figure()

% Magnet induction 
sys.magnet=9.3993;

% Isotopes, labels use DFT atom numbering
sys.isotopes={'103Rh','31P','31P','31P','1H','1H'};
sys.labels={'Rh1','P5','P6','P7','H2','H3'};
 
% Chemical shifts, ppm (expt)
inter.zeeman.scalar=cell(1,6);
inter.zeeman.scalar{1}= -0.0739;
inter.zeeman.scalar{2}=-20.4895;
inter.zeeman.scalar{3}= -6.0973;
inter.zeeman.scalar{4}= -6.0973;
inter.zeeman.scalar{5}= -9.4500;
inter.zeeman.scalar{6}=-19.1800;

% Atomic coordinates (from a DFT calculation)
inter.coordinates={[ 0.000002   -0.492922   -0.126256];  % Rh atom
                   [-0.000007    1.915161   -0.141840];  % in symm plane
                   [-2.301980   -0.775654   -0.275577];  % symm related
                   [ 2.301984   -0.775648   -0.275579];  % symm related
                   [ 0.000002   -0.625132   -1.707087];  % opposite to Cl
                   [ 0.000005   -2.096679   -0.129138]}; % 90 deg to Rh-Cl

% Chemical shift anisotropies (from DFT)
inter.zeeman.matrix{1}=-remtrace([-409.3404     -0.0001      0.0010 
                                     0.0003   -446.5389     22.4133
                                     0.0010     13.3662   -274.5494]);
inter.zeeman.matrix{2}=-remtrace([ 369.8715     -0.0006      0.0006
                                    -0.0004    430.3194    -23.5450
                                     0.0003     -8.6198    366.2065]);
inter.zeeman.matrix{3}=-remtrace([ 427.5392      3.8157     -3.1822
                                    14.4971    325.6065      4.0413
                                     3.1188      0.7505    327.8693]);
inter.zeeman.matrix{4}=-remtrace([ 427.5391     -3.8158      3.1814
                                   -14.4972    325.6065      4.0420
                                    -3.1191      0.7503    327.8693]);
inter.zeeman.matrix{5}=-remtrace([  49.6034      0.0000      0.0000
                                     0.0000     46.1039      0.0419
                                     0.0000      0.1467     37.9608]);
inter.zeeman.matrix{6}=-remtrace([  45.9814      0.0000      0.0000
                                     0.0000     31.0552     -1.7582
                                     0.0000      1.2623     34.1418]);

% J-couplings, Hz (DFT signs)
inter.coupling.scalar=cell(6);  
inter.coupling.scalar{idxof(sys,'Rh1'),idxof(sys,'P5')} =  89.0599;
inter.coupling.scalar{idxof(sys,'Rh1'),idxof(sys,'P6')} = 103.4315;
inter.coupling.scalar{idxof(sys,'Rh1'),idxof(sys,'P7')} = 103.4315;
inter.coupling.scalar{idxof(sys,'Rh1'),idxof(sys,'H3')} = -25.4251;
inter.coupling.scalar{idxof(sys,'Rh1'),idxof(sys,'H2')} = -13.8142;

% Liouville space, no approximations
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Redfield + empirical relaxation theory
inter.relaxation={'redfield'};
inter.rlx_keep='secular';
inter.equilibrium='dibari';
inter.tau_c={50e-12};
inter.temperature=298;

% Spinach housekeeping
spin_system=create(sys,inter); 
spin_system=basis(spin_system,bas);

% Sequence parameters
parameters.spins={'103Rh'};
parameters.coil=coil_state(spin_system,'L+','103Rh');
parameters.decouple={};
parameters.offset=0;
parameters.sweep=500;
parameters.npoints=256;
parameters.zerofill=1024;
parameters.axis_units='ppm';

% Thermal equilibrium NMR 
rho=equilibrium(spin_system);

% Apply pi/2 pulse to 103Rh
Sy=operator(spin_system,'Ly','103Rh');
rho=step(spin_system,Sy,rho,pi/2);
parameters.rho0=rho;

% Simulation, apodisation, Fourier transform
fid=liquid(spin_system,@acquire,parameters,'nmr');
fid=apodisation(spin_system,fid,{{'exp',6}});
spec=-real(fftshift(fft(fid,parameters.zerofill)));

% Normal NMR spectrum in all 4 panels
kfigure(); scale_figure([1.75 1.10]);
subplot(2,2,1); plot_1d(spin_system,spec,parameters); hold on;
subplot(2,2,2); plot_1d(spin_system,spec,parameters); hold on;
subplot(2,2,3); plot_1d(spin_system,spec,parameters); hold on;
subplot(2,2,4); plot_1d(spin_system,spec,parameters); hold on;

% ========= Panel 1: secular H, diagonal R ==========

% Rotating frame Hamiltonian
H_sec=hamiltonian(assume(spin_system,'nmr'));

% Diagonal relaxation superoperator 
% with 0.01 s^{-1} singlet pumping 
spin_system.rlx.keep='diagonal';
R_diag=relaxation(spin_system); 
rho=singlet(spin_system,5,6)/4; rho(1)=0;
R_diag=magpump(spin_system,R_diag,rho,0.01);

% Evolution propagator, dt arbitrary
P=propagator(spin_system,H_sec+1i*R_diag,1e-3);

% Compute the steady state
rho=steady(spin_system,P);

% Apply pi/2 pulse to 103Rh
Sy=operator(spin_system,'Ly','103Rh');
rho=step(spin_system,Sy,rho,pi/2);
parameters.rho0=rho;

% Simulation, apodisation, scaling, Fourier transform
fid=liquid(spin_system,@acquire,parameters,'nmr');
fid=apodisation(spin_system,fid,{{'exp',6}});
spec=-real(fftshift(fft(fid,parameters.zerofill)));

% Plotting (10x for PHIP) 
subplot(2,2,1); plot_1d(spin_system,10*spec,parameters); 
xlim([-30 15]); ylim([-0.25e-6 2.25e-6]); kytickfix;
kylabel('signal intensity, a.u.'); set(gca,'Toolbar',[]); kletter('A');
klegend({'NMR at 298K','SABRE-X ($H_{\textrm{sec}}$, $R_{\textrm{diag}}$){ }'});
text(0.8,0.2,'\times 10','Units','normalized','FontSize',14,'Color',[1 0.5 0]);

% ========= Panel 2: full H, diagonal R ==========

% Laboratory frame Hamiltonian
H_lab=hamiltonian(assume(spin_system,'labframe'));

% Diagonal relaxation superoperator 
% with 0.01 s^{-1} singlet pumping 
spin_system.rlx.keep='diagonal';
R_diag=relaxation(spin_system); 
rho=singlet(spin_system,5,6)/4; rho(1)=0;
R_diag=magpump(spin_system,R_diag,rho,0.01);

% Evolution propagator, dt arbitrary
P=propagator(spin_system,H_lab+1i*R_diag,1e-3);

% Compute the steady state
rho=steady(spin_system,P);

% Apply pi/2 pulse to 103Rh
Sy=operator(spin_system,'Ly','103Rh');
rho=step(spin_system,Sy,rho,pi/2);
parameters.rho0=rho;

% Simulation, apodisation, scaling, Fourier transform
fid=liquid(spin_system,@acquire,parameters,'nmr');
fid=apodisation(spin_system,fid,{{'exp',6}});
spec=-real(fftshift(fft(fid,parameters.zerofill)));

% Plotting (10x for PHIP) 
subplot(2,2,2); plot_1d(spin_system,10*spec,parameters); 
xlim([-30 15]); ylim([-0.25e-6 2.25e-6]); kytickfix;
kylabel('signal intensity, a.u.'); set(gca,'Toolbar',[]); kletter('B');
klegend({'NMR at 298K','SABRE-X ($H_{\textrm{lab}}$, $R_{\textrm{diag}}$){ }'});
text(0.8,0.2,'\times 10','Units','normalized','FontSize',14,'Color',[1 0.5 0]);

% ========= Panel 3: secular H, full R ==========

% Rotating frame Hamiltonian
H_sec=hamiltonian(assume(spin_system,'nmr'));

% Full relaxation superoperator 
% with 0.01 s^{-1} singlet pumping 
spin_system.rlx.keep='labframe'; 
R_full=relaxation(spin_system); 
rho=singlet(spin_system,5,6)/4; rho(1)=0;
R_full=magpump(spin_system,R_full,rho,0.01);

% Evolution propagator, dt arbitrary
P=propagator(spin_system,H_sec+1i*R_full,1e-3);

% Compute the steady state
rho=steady(spin_system,P);

% Apply pi/2 pulse to 103Rh
Sy=operator(spin_system,'Ly','103Rh');
rho=step(spin_system,Sy,rho,pi/2);
parameters.rho0=rho;

% Simulation, apodisation, scaling, Fourier transform
fid=liquid(spin_system,@acquire,parameters,'nmr');
fid=apodisation(spin_system,fid,{{'exp',6}});
spec=-real(fftshift(fft(fid,parameters.zerofill)));

% Plotting (0.05x for PHIP)
subplot(2,2,3); plot_1d(spin_system,0.05*spec,parameters); 
xlim([-30 15]); kylabel('signal intensity, a.u.'); 
kletter('C'); set(gca,'Toolbar',[]); kytickfix;
klegend({'NMR at 298K','SABRE-X ($H_{\textrm{sec}}$, $R_{\textrm{full}}$){ }'});
text(0.8,0.2,'\times 0.05','Units','normalized','FontSize',14,'Color',[1 0.5 0]);

% ========= Panel 4: full H, full R ==========

% Laboratory frame Hamiltonian
H_lab=hamiltonian(assume(spin_system,'labframe'));

% Full relaxation superoperator 
% with 0.01 s^{-1} singlet pumping 
spin_system.rlx.keep='labframe'; 
R_full=relaxation(spin_system); 
rho=singlet(spin_system,5,6)/4; rho(1)=0;
R_full=magpump(spin_system,R_full,rho,0.01);

% Evolution propagator, dt arbitrary
P=propagator(spin_system,H_lab+1i*R_full,1e-3);

% Compute the steady state
rho=steady(spin_system,P);

% Apply pi/2 pulse to 103Rh
Sy=operator(spin_system,'Ly','103Rh');
rho=step(spin_system,Sy,rho,pi/2);
parameters.rho0=rho;

% Simulation, apodisation, scaling, Fourier transform
fid=liquid(spin_system,@acquire,parameters,'nmr');
fid=apodisation(spin_system,fid,{{'exp',6}});
spec=-real(fftshift(fft(fid,parameters.zerofill)));

% Plotting (0.05x for PHIP)
subplot(2,2,4); plot_1d(spin_system,0.05*spec,parameters); 
xlim([-30 15]); kylabel('signal intensity, a.u.'); 
kletter('D'); kytickfix; set(gca,'Toolbar',[]);
klegend({'NMR at 298K','SABRE-X ($H_{\textrm{lab}}$, $R_{\textrm{full}}$){ }'});
text(0.8,0.2,'\times 0.05','Units','normalized','FontSize',14,'Color',[1 0.5 0]);

end

