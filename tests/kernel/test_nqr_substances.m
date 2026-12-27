% Test: kernel/nqr_substances | NQR pulse on independent substances
% Compares Hilbert input with explicit spin-one Liouville blocks.
% Syntax:
%
%                  result=test_nqr_substances()
%
% Outputs:
%
%    result - RF operator and pulse-acquire spectrum checks
%
% talos@spindynamics.org

function result=test_nqr_substances()

% Define two independent nitrogen sites
result=new_test_result('kernel/nqr_substances','NQR pulse on independent substances',...
                       'each RF commutator must act within its own substance.');
sys.magnet=0; sys.isotopes={'14N','14N'};
inter.chem.parts={1,2}; inter.chem.concs=[1 1];
bas.formalism='zeeman-hilb'; bas.approximation={'none','none'};
spin_system=test_spin_system(sys,inter,bas);

% Axial quadrupole splittings and transverse RF operators
X=sparse([0 1 0; 1 0 1; 0 1 0])/sqrt(2);
Y=sparse([0 -1i 0; 1i 0 -1i; 0 1i 0])/sqrt(2);
Q=sparse(diag([1 -2 1]))/3;
H=2*pi*blkdiag(900*Q,1100*Q);
parameters.Lx=blkdiag(X,X); parameters.Ly=blkdiag(Y,Y);
parameters.rho0=blkdiag(Q,Q); parameters.coil=parameters.Lx;
parameters.rf_frq=1000; parameters.rf_pwr=2*pi*200;
parameters.rf_dur=1e-4; parameters.spc_dim=1;
parameters.sweep=[800 1200]; parameters.npoints=5;

% Construct each commutator by column vectorisation
comm=@(A)kron(speye(3),A)-kron(transpose(A),speye(3));
reference=parameters;
reference.Lx=blkdiag(comm(X),comm(X));
reference.Ly=blkdiag(comm(Y),comm(Y));
reference.rho0=[Q(:); Q(:)]; reference.coil=[X(:); X(:)];
drift=2*pi*blkdiag(900*comm(Q),1100*comm(Q));

% Exempt each identity from the anticommutator damping
unit=speye(3); decay=-100*(speye(9)-unit(:)*unit(:)'/3);
bas.formalism='zeeman-liouv';
liouv=test_spin_system(sys,inter,bas);
expected=nqr_pa(liouv,reference,drift,blkdiag(decay,decay),sparse(18,18));
actual=nqr_pa(spin_system,parameters,H,-50*speye(6),sparse(6,6));

% Allow roundoff in propagation and frequency-domain inversion
result=test_true(result,'finite excitation',norm(expected)>0,'the reference must produce a signal');
result=test_close(result,'NQR spectrum',actual,expected,1e-12,1e-10,...
                  'the pulse and acquisition must respect both blocks');
[~,converted]=sim2liouv(spin_system,parameters,H,[],[]);
for field={'Lx','Ly'}

    % Compare the complete RF matrices
    result=test_close(result,field{1},converted.(field{1}),reference.(field{1}),0,0,...
                      'the two spin-one blocks must span 18 Liouville dimensions');

end

end

