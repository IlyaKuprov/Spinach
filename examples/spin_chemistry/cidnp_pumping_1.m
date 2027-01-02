% Relaxation and pumping generator for chemically amplified NOEs
% (https://doi.org/10.1016/j.jmr.2004.01.011). The displayed G uses
% normalised [U Hz Fz -HzFz] coordinates. For the positive product
% coordinate and overall minus sign in Equation 2, the rate block
% is -D*G(2:4,2:4)*D with D=diag([1 1 -1]). The first column includes
% equilibrium relaxation as well as pumping.
%
% Calculation time: seconds.
%
% ilya.kuprov@weizmann.ac.il

function cidnp_pumping_1()

% Magnet field
sys.magnet=14.1;

% Isotopes
sys.isotopes={'1H','19F'};

% Chemical shifts
inter.zeeman.scalar={0.0, 0.0};

% Chemical shift anisotropies (DFT)
inter.zeeman.eigs{1}=[0 0 0];
inter.zeeman.euler{1}=[0 0 0];
inter.zeeman.eigs{2}=[-47 -16  63];
inter.zeeman.euler{2}=[0 0 0];

% Coordinates (DFT)
inter.coordinates={[0 0 0],[0 2.60 0]};

% J-coupling (expt)
inter.coupling.scalar=cell(2,2);
inter.coupling.scalar{1,2}=50;

% Relaxation theory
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

% Get relaxation matrix
R=relaxation(spin_system);

% Build relevant states
U=unit_state(spin_system);        
Hz=state(spin_system,{'Lz'},{1}); 
Fz=state(spin_system,{'Lz'},{2}); 
HzFz=state(spin_system,{'Lz','Lz'},{1,2});
U=U/norm(U,2); Hz=Hz/norm(Hz,2);
Fz=Fz/norm(Fz,2); HzFz=HzFz/norm(HzFz,2);

% Add pumping in multiples of each spin's 
% thermal polarisation per second
rho_eq=equilibrium(spin_system);
R=magpump(spin_system,R,Hz,1.3*real(Hz'*rho_eq));
R=magpump(spin_system,R,Fz,34.0*real(Fz'*rho_eq));

% Build active space projector
P=[U Hz Fz -HzFz];

% Display the generator in the normalised [U Hz Fz -HzFz] basis
disp('G in [U Hz Fz -HzFz]:'); disp(P'*R*P);

end

