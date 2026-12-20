% Three-site position exchange for a deuterium nucleus. The sites
% differ in quadrupolar tensor orientation, not chemical shift.
% Direct 2H acquisition uses a 2.5 microsecond dwell at 8.5 kHz MAS.
% Set to reproduce Figure 2 in:
%
%            https://doi.org/10.1016/j.jmr.2021.106974
%
% Calculation time: seconds.
%
% umitakbey@gmail.com
% ilya.kuprov@weizmann.ac.il

function fig2_three_site()

% Magnet field
sys.magnet=9.4;

% Spin system
sys.isotopes={'2H','2H', '2H'};

% Quadrupolar interactions
[Q1,Q2, Q3]=weblab2nqi(0.16e6,0,1,0,acos(1/3),2*pi/3);
inter.coupling.matrix{1,1}=Q1;
inter.coupling.matrix{2,2}=Q2;
inter.coupling.matrix{3,3}=Q3;
inter.chem.parts={1,2,3};

% Kinetics
inter.chem.reactions={struct('reactants',1,'products',2,...
                             'matching',[1 2],'rate',1e4),...
                      struct('reactants',1,'products',3,...
                             'matching',[1 3],'rate',1e4),...
                      struct('reactants',2,'products',1,...
                             'matching',[2 1],'rate',1e4),...
                      struct('reactants',2,'products',3,...
                             'matching',[2 3],'rate',1e4),...
                      struct('reactants',3,'products',1,...
                             'matching',[3 1],'rate',1e4),...
                      struct('reactants',3,'products',2,...
                             'matching',[3 2],'rate',1e4)};
inter.chem.concs=[1.0 1.0 1.0];

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none', 'none', 'none'};

% Enable zero track elimination
sys.enable={'zte'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Sequence parameters
parameters.spins={'2H'};
parameters.rho0=state(spin_system,'L+','2H');
parameters.coil=coil_state(spin_system,'L+','2H');
parameters.decouple={};
parameters.offset=0;
parameters.sweep=0.4e6;
parameters.npoints=1024;
parameters.zerofill=1024;
parameters.axis_units='kHz';
parameters.invert_axis=1;
parameters.grid='rep_2ang_800pts_sph';

% MAS parameters
parameters.rate=8500;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.max_rank=25;

% Acquisition
fid=singlerot(spin_system,@acquire,parameters,'nmr');

% Apodisation
fid=apodisation(spin_system,fid,{{'none'}});

% Fourier transform
spectrum=fftshift(fft(fid,parameters.zerofill));

% Plotting
kfigure(); plot_1d(spin_system,real(spectrum),parameters);

end

