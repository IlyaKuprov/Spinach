% Compares R- and S-RESPDOR dephasing in a model 13C-14N pair
% at matched field, MAS rate, offsets, and saturation RF amplitude.
% Uses the Grenoble R and S pulse schedules with common interactions
% and echo RF. A reduced quadrupolar coupling and a small powder
% grid keep the first-order high-field demonstration short.
% This is a schedule comparison, not a reproduction of a particular
% material or figure. See the two sequence references:
%
%                https://doi.org/10.1039/B611447D
%            https://doi.org/10.1016/j.jmr.2011.12.009
%
% talos@spindynamics.org

function respdor_pair()

% Model carbon-nitrogen pair
sys.magnet=2*pi*600e6/spin('1H');
sys.isotopes={'13C','14N'};

% Carbon-nitrogen coupling tensor
inter.coupling.eigs={[] [-1000 -1000 2000]; [] []};
inter.coupling.euler={[] deg2rad([0 30 0]); [] []};

% Nitrogen quadrupolar coupling tensor
inter.coupling.matrix=cell(2,2);
inter.coupling.matrix{2,2}=eeqq2nqi(100e3,0,1,[0 0 0]);

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Local workers
sys.parallel={'processes',4};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Shared experimental settings
parameters.spins=spin_system.comp.isotopes;
parameters.rate=10000;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.offset=[0 0];

% Rotor harmonics and powder grid
parameters.max_rank=12;
parameters.grid='leb_2ang_rank_11';

% Echo and saturation RF amplitudes
parameters.echo_rf=100e3;
parameters.sat_rf=40e3;

% R-RESPDOR timing
parameters.sequence='R';
parameters.ncycles=1:12;
parameters.sat_time=2/parameters.rate;

% Longitudinal preparation and detection
parameters.rho0=state(spin_system,'Lz','13C');
parameters.coil=-coil_state(spin_system,'Lz','13C');

% Simulate the R-RESPDOR echoes
curve_r=singlerot(spin_system,@respdor,parameters,'nmr');

% Two rotor periods per R block in each arm
time_r=4*parameters.ncycles/parameters.rate;

% S-RESPDOR timing
parameters.sequence='S';
parameters.ncycles=0:4;
parameters.sat_time=1/parameters.rate;

% Transverse preparation and detection
parameters.rho0=state(spin_system,'Lx','13C');
parameters.coil=coil_state(spin_system,'L+','13C');

% Simulate the S-RESPDOR echoes
curve_s=singlerot(spin_system,@respdor,parameters,'nmr');

% Six rotor periods per S block in each arm
time_s=12*parameters.ncycles/parameters.rate;

% Omit unresolved references by leaving their contrast undefined
contrast_r=nan(size(time_r));
contrast_s=nan(size(time_s));

% Select reference echoes whose magnitude exceeds the zero tolerance
valid_r=abs(curve_r(1,:))>spin_system.tols.liouv_zero;
valid_s=abs(curve_s(1,:))>spin_system.tols.liouv_zero;

% Normalise only after powder averaging
contrast_r(valid_r)=real(curve_r(3,valid_r)./curve_r(1,valid_r));
contrast_s(valid_s)=real(curve_s(3,valid_s)./curve_s(1,valid_s));

% Plot contrast against the combined duration of the two recoupling arms
kfigure(); plot(1e3*time_r,contrast_r,'o-',1e3*time_s,contrast_s,'s-');
kxlabel('Total recoupling time, ms');
kylabel('$\Delta S/S_0$'); klegend({'R-RESPDOR','S-RESPDOR'}); kgrid;

end


