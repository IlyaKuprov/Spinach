% Test: kernel/sodd_order | Spin-orbit dipolar tensor order
% Checks electron-proton cross terms in the laboratory Hamiltonian. Syntax:
%
%                     result=test_sodd_order()
%
% Outputs:
%
%    result  - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_sodd_order()

% Register the ordered dipolar coupling check
result=new_test_result('kernel/sodd_order','Spin-orbit dipolar tensor order',...
                       'Each g factor must scale the component of its own spin.');

% Put the proton on the bisector of the electron X and Z axes
sys.magnet=0.33;
sys.isotopes={'E','1H'};
sys.enable={'sodd'};
inter.zeeman.matrix={diag([2 2.1 2.4]),[]};
inter.coordinates={[0 0 0],[1 0 1]};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Project the coupling Hamiltonian onto Pauli products
[H,Q]=hamiltonian(assume(spin_system,'labframe','couplings'));
H=H+orientation(Q,[0 0 0]);
X=[0 1;1 0];
Z=diag([1 -1]);
zx=trace(H*kron(Z,X));
xz=trace(H*kron(X,Z));

% Both spatial cross terms are -3/2 times the dipolar prefactor
constants=spin_constants();
d=prod(spin_system.inter.gammas)*constants.hbar*constants.mu0/(4*pi*(sqrt(2)*1e-10)^3);
result=test_close(result,'SzIx and SxIz',[zx xz],-1.5*d*[2.4 2]/constants.freeg,0,1e-12,...
                  'SzIx scales with gzz and SxIz with gxx');

end

