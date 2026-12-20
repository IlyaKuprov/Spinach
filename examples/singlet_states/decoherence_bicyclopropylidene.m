% Long-lived spin states in the bicyclopropylidene molecule
% (8 protons, 65536-dimensional Liouville space). The relaxation
% superoperator accounts for every dipolar coupling and every
% CSA tensor in the system.
%
% The example prints the 20 eigenvalues of R nearest +1 s^-1.
% For a mode with eigenvalue lambda, the decay rate is
% -real(lambda) in s^-1 because relaxation evolves as exp(R*t).
%
% Calculation time: hours
%
% hannah.hogben@chem.ox.ac.uk
% ilya.kuprov@weizmann.ac.il

function decoherence_bicyclopropylidene()

% Read coordinates, shifts, J-couplings, and CSAs from vacuum DFT
[sys,inter]=g2spinach(gparse('../standard_systems/bicyclopropylidene.log'),...
                      {'H'},31.8,[]);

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

% List the 20 relaxation generator eigenvalues nearest +1 s^-1
disp('Relaxation generator eigenvalues nearest +1 s^-1:');
disp(eigs(R-speye(size(R)),20,'SM')+1);

end

