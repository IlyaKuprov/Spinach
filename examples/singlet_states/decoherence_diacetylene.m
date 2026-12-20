% Long-lived spin states in the diacetylene molecule (2 protons, 
% 4 carbons, 4096-dimensional Liouville space). The relaxation
% superoperator accounts for every dipolar coupling and every CSA
% tensor in the system.
%
% Both searches select eigenvalues of R nearest +1 s^-1. The
% stationary identity is eligible, so the two states displayed
% need not both decay. A mode decays at -real(lambda) in s^-1.
%
% Calculation time: seconds
%
% yesu.feng@duke.edu
% ilya.kuprov@weizmann.ac.il

function decoherence_diacetylene()

% Read coordinates, shifts, J-couplings, and CSAs from vacuum DFT
[sys,inter]=g2spinach(gparse('../standard_systems/diacetylene.log'),...
                      {'H','C'},[31.8 182.4],[]);

% Set magnet field to 14.1 Tesla
sys.magnet=14.1;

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
disp(' '); format('long');

% List the 20 relaxation generator eigenvalues nearest +1 s^-1
disp('20 relaxation generator eigenvalues nearest +1 s^-1:');
disp(eigs(R-speye(size(R)),20,'SM')+1);

% Project the generator onto the normalised central carbon singlet
S=singlet(spin_system,1,2); S=S/norm(S,2);
disp('Signed generator projection onto the two-carbon singlet, s^-1:');
disp(S'*R*S);

% Select two eigenvectors by smallest shifted eigenvalue magnitude
[v,~]=eigs(R-speye(size(R)),2,'SM');

% Inspect both modes, including any stationary component
disp('Selected generator eigenvector 1:');
stateinfo(spin_system,v(:,1),100);
disp('Selected generator eigenvector 2:');
stateinfo(spin_system,v(:,2),100);

end

