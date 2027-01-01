% A better version of Figure 2A in IK's paper on chemically 
% amplified NOEs (https://doi.org/10.1016/j.jmr.2004.01.011).
%
% Calculation time: seconds.
%
% ilya.kuprov@weizmann.ac.il

function cidnp_pumping_2()

% Magnet field
sys.magnet=14.1;

% Isotopes
sys.isotopes={'1H','19F'};

% Chemical shifts
inter.zeeman.scalar={0.0, 0.0};

% Chemical shift anisotropies (DFT)
inter.zeeman.eigs{1}=[-34  17  17];
inter.zeeman.euler{1}=[0 0 0];
inter.zeeman.eigs{2}=[-47 -16  63];
inter.zeeman.euler{2}=[0 0 0];

% Coordinates (DFT)
inter.coordinates={[0 0 0],[0 2.60 0]};

% J-coupling (expt)
inter.coupling.scalar=cell(2,2);
inter.coupling.scalar{1,2}=50;

% Relaxation theories
inter.relaxation={'redfield'};
inter.rlx_keep='secular';
inter.tau_c={110e-12};
inter.equilibrium='IME';
inter.temperature=298;

% Formalism and basis
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Get the Hamiltonian
H=hamiltonian(assume(spin_system,'nmr'));

% Get relaxation matrix
R=relaxation(spin_system);

% Get detection states
Hz=state(spin_system,{'Lz'},{1}); 
Fz=state(spin_system,{'Lz'},{2}); 
HzFz=state(spin_system,{'Lz','Lz'},{1,2});
coil=[Fz -HzFz Hz];

% Add pumping in multiples of each spin's 
% thermal polarisation per second
rho_eq=equilibrium(spin_system);
R=magpump(spin_system,R,Hz,1.3*real(Hz'*rho_eq));
R=magpump(spin_system,R,Fz,34.0*real(Fz'*rho_eq));

% Run the evolution
answer=evolution(spin_system,H+1i*R,coil,rho_eq,0.1,40,'multichannel');

% Do the plotting
time_axis=linspace(0,4,41);
kfigure(); scale_figure([1.5 1.0]);
subplot(1,3,1); plot(time_axis,real(answer(1,:)));
kylabel('$F_{\mathrm{Z}}$'); kxlabel('time, s'); 
kytickfix; kgrid; ylim padded;
subplot(1,3,2); plot(time_axis,real(answer(2,:)));
kylabel('$-H_{\mathrm{Z}}F_{\mathrm{Z}}$'); kgrid;
kxlabel('time, s'); kytickfix; ylim padded;
subplot(1,3,3); plot(time_axis,real(answer(3,:)));
kylabel('$H_{\mathrm{Z}}$'); ylim padded;
kytickfix; kxlabel('time, s'); kgrid;

end

