% Relative initial speeds of 15N longitudinal magnetisation and
% the 15N singlet state in urea under Redfield relaxation. The
% superoperator includes every dipolar coupling and CSA tensor.
% These speeds do not determine the lifetimes of the two states.
%
% Calculation time: seconds
%
% ilya.kuprov@weizmann.ac.il

function decoherence_urea()

% Read coordinates, shifts, J-couplings, and CSAs from vacuum DFT
[sys,inter]=g2spinach(gparse('../standard_systems/urea.log'),...
                      {'H','N'},[30.0 166.0],[]);

% Isotope substitution
[sys,inter]=isoswap(sys,inter,find(strcmp(sys.isotopes,'14N')),'15N');

% Set magnet field to 1.0 Tesla
sys.magnet=1.0;

% Tighten up the tolerances
sys.tols.rlx_integration=1e-5;

% Set relaxation theory parameters
inter.relaxation={'redfield'};
inter.equilibrium='zero';
inter.rlx_keep='labframe';
inter.tau_c={100e-12};

% Relaxation superoperator accuracy
sys.tols.rlx_integration=1e-5;
sys.tols.rlx_zero=1e-5;

% Use complete basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Build the relaxation superoperator
R=relaxation(spin_system);

% Get the Lz and the singlet for 15N
Lz=state(spin_system,'Lz','15N');
S=singlet(spin_system,1,4);

% Compare relative initial speeds under relaxation
disp(['Norm of R|Lz>: ' num2str(norm(R*Lz,2)/norm(Lz,2))]);
disp(['Norm of R|S>:  ' num2str(norm(R*S,2)/norm(S,2))]);

end

