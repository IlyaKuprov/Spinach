% Test: kernel/dynamic_equilibrium_frontends | Dynamic equilibrium front ends
% Tests equilibrium and residual-order dynamic front-end kernels. Syntax:
%
%                    result=test_dynamic_equilibrium_frontends()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test exercises thermalize(), steady(), and residual() on compact
% Liouville-space systems with fixed-point references and the signed axial residual splitting.
%
% ilya.kuprov@weizmann.ac.il

function result=test_dynamic_equilibrium_frontends()

% Announce the test target
fprintf('TESTING: Dynamic equilibrium front ends\n');

% State the dynamic equilibrium target of the test
result=new_test_result('kernel/dynamic_equilibrium_frontends',...
                       'Dynamic equilibrium front ends',...
                       'thermalisation and steady-state helpers must produce explicit fixed points.');

% Check IME and DiBari thermalisation branches
result=test_thermalisation(result);

% Check Newton and squaring steady-state solvers
result=local_test_steady(result);

% Check weak residual-order tensor reduction
result=local_test_residual(result);

end

% Check thermalisation in Liouville space
function result=test_thermalisation(result)

% Build a one-spin spherical-tensor Liouville-space system
spin_system=liouville_system();
dim=spin_system.bas.offsets(end);
unit=unit_state(spin_system);
R=-diag([0;ones(dim-1,1)]);
R=sparse(R);
rho_eq=unit+0.1*state(spin_system,'Lz','1H');

% Thermalise by the inhomogeneous master equation route
R_ime=thermalize(spin_system,R,[],[],rho_eq,'IME');
result=test_close(result,'thermalize IME fixed point',R_ime*rho_eq,zeros(dim,1),1e-14,1e-14,...
                  'thermalize() IME mode must make the requested equilibrium state stationary');

% Set the proton Zeeman gap to one thermal energy
Z=operator(spin_system,'Lz','1H','left');
omega=spin('1H')*spin_system.inter.magnet;
temperature=spin_system.tols.hbar*omega/spin_system.tols.kbol;
R_dibari=thermalize(spin_system,R,-omega*Z,temperature,[],'dibari');

% For a spin half, Z squared is one quarter of the identity
R_ref=R*(cosh(0.5)*speye(dim)-2*sinh(0.5)*Z);
result=test_close(result,'thermalize DiBari product',R_dibari,R_ref,1e-14,1e-14,...
                  'thermalize() DiBari mode must multiply relaxation by the imaginary-time propagator');

% A zero laboratory Hamiltonian requires no thermal correction
R_zero=thermalize(spin_system,R,sparse(dim,dim),temperature,[],'dibari');
result=test_close(result,'zero splittings',R_zero,R,0,0,...
                  'The zero matrix is a valid left product with a uniform Gibbs distribution.');

% A small Hilbert decay matrix is not a Liouville-space relaxation map
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
hilbert=basis(spin_system,bas);
rejected=false;
try
    thermalize(hilbert,-1.5e-10*eye(2),operator(hilbert,'Lz',1),temperature,[],'dibari');
catch err
    rejected=strcmp(err.identifier,'Spinach:thermalize:hilbertMethod');
end
result=test_true(result,'Hilbert DiBari guard',rejected,...
                 'The formalism check must not depend on the scale of the decay matrix.');

% Build a six-level damping map rounded entrywise to the relaxation tolerance
sys.magnet=9.4;
sys.isotopes={'17O'};
inter.relaxation={'damp'};
inter.damp_rate=2;
inter.equilibrium='zero';
inter.temperature=0.05;
inter.rlx_keep='labframe';
bas.formalism='zeeman-liouv';
zeeman=test_spin_system(sys,inter,bas);
bare=relaxation(zeeman);
target=equilibrium(zeeman);

% Entrywise rounding must not look like a thermal correction
R=thermalize(zeeman,bare,[],[],target,'IME');
result=test_close(result,'rounded bare map',R*target,0*target,1e-14,0,...
                  'A rounded bare map must be accepted and made stationary at the target.');

% A map that has already been thermalised must still be refused
rejected=false;
try
    thermalize(zeeman,R,[],[],target,'IME');
catch err
    rejected=contains(err.message,'thermalized already');
end
result=test_true(result,'repeated thermalisation',rejected,...
                 'The round-off allowance must not hide a thermal correction.');

% Unrelated substances must not hide the correction either
sys.isotopes=repmat({'1H'},1,5);
inter.chem.parts={1,2,3,4,5};
inter.chem.concs=ones(1,5);
inter.damp_rate=2e-4;
inter.equilibrium='IME';
sys.tols.rlx_zero=1e-5;
bas.approximation=repmat({'none'},1,5);
mixture=test_spin_system(sys,inter,bas);
rejected=false;
try
    thermalize(mixture,relaxation(mixture),[],[],equilibrium(mixture),'IME');
catch err
    rejected=contains(err.message,'thermalized already');
end
result=test_true(result,'repeated thermalisation of a mixture',rejected,...
                 'A thermal source must be recognised regardless of the number of substances.');

% Cancellation at high rates must not look like a thermal correction
zeeman.rlx.equilibrium='IME';
zeeman.rlx.damp_rate=1e8;
R=relaxation(zeeman);
result=test_close(result,'rapid damping',R*target/zeeman.rlx.damp_rate,0*target,1e-14,0,...
                  'A fast bare map must be thermalised within relative round-off.');

end

% Test the steady-state solvers
function result=local_test_steady(result)

% Build a one-spin spherical-tensor Liouville-space system
spin_system=liouville_system();
dim=spin_system.bas.offsets(end);

% Recover the longitudinal polarisation after repeated 80 microsecond cycles
target=[1; 0; 5e-5; 0];
R=(target*[1 0 0 0]-eye(dim))/25;
rho_obs=steady(spin_system,expm(80e-6*R),[],'squaring');
result=test_close(result,'steady short cycle',rho_obs,target,1e-12,0,...
                  'squaring must retain the weak thermalisation source');

% A 100 ns cycle must not look stationary on the first square
try
    rho_obs=steady(spin_system,expm(100e-9*R),[],'squaring');
    accurate=norm(rho_obs-target,2)<=spin_system.tols.stst_tol;
catch err
    accurate=strcmp(err.identifier,'Spinach:steady:convergence');
end
result=test_true(result,'steady slow relaxation',accurate,...
                 'small changes between powers must not certify a distant steady state');

% Preserve a conserved mode independent of the unit coordinate
P=diag([1 1 0.5 0.5]);
P(3,1)=0.05;
guess=[1; 0.3; 0; 0];
rho_obs=steady(spin_system,P,guess,'squaring');
result=test_close(result,'steady additional conserved mode',rho_obs,[1; 0.3; 0.1; 0],...
                  1e-10,1e-10,'a stationary component retains its initial amplitude');

% Construct a contractive affine propagator with a known fixed point
rho_ss=zeros(dim,1);
rho_ss(1)=1.0;
rho_ss(2)=0.20;
rho_ss(3)=-0.10;
rho_ss(4)=0.05;
contract=diag([0.25 0.50 0.75]);
P=zeros(dim);
P(1,1)=1.0;
P(2:end,1)=(eye(dim-1)-contract)*rho_ss(2:end);
P(2:end,2:end)=contract;
P=sparse(P);

% Check that the constructed propagator has the intended steady state
result=test_close(result,'steady constructed fixed point',P*rho_ss,rho_ss,1e-14,1e-14,...
                  'the test propagator is contractive around the reference fixed point');

% Recover the fixed point by Newton iteration
rho_obs=steady(spin_system,P,[],'newton');
result=test_close(result,'steady Newton solver',rho_obs,rho_ss,1e-12,1e-12,...
                  'steady() Newton mode must recover the fixed point of the propagator');

% Recover the fixed point by repeated squaring
rho_obs=steady(spin_system,P,[],'squaring');
result=test_close(result,'steady squaring solver',rho_obs,rho_ss,1e-10,1e-10,...
                  'steady() squaring mode must converge to the same fixed point');

% A Gibbs guess may differ by one floating-point spacing after trace normalisation
spin_system.chem.concs=0.7;
guess=0.7*rho_ss;
guess(1)=0.7+eps(0.7);
for method={'newton','squaring'}
    rho_obs=steady(spin_system,P,guess,method{1});
    result=test_true(result,['round-off in ' method{1}],rho_obs(1)==0.7,...
                     'Accepted guesses must carry the exact prescribed concentration.');
end

end

% Check residual interactions in a heteronuclear system
function result=local_test_residual(result)

% Build a heteronuclear spin system with coordinates and weak order
sys.magnet=5.9;
sys.isotopes={'1H','13C'};
inter.zeeman.scalar={5.0,65.0};
inter.coupling.scalar=cell(2);
inter.coupling.scalar{1,2}=140.0;
inter.coupling.scalar{2,2}=0.0;
inter.coordinates={[0.0 0.0 0.0];[0.6 0.7 0.8]};
inter.order_matrix={diag([1e-3 2e-3 -3e-3])};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Store the original coupling tensor and apply residual ordering
J_before=spin_system.inter.coupling.matrix{2,3};
spin_system=residual(spin_system);
J_after=spin_system.inter.coupling.matrix{2,3};

% The axial splitting is the contraction with the traceless order tensor
splitting=sum(diag(inter.order_matrix{1}).*diag(J_before));
result=test_close(result,'residual axial splitting',J_after(3,3)-J_after(1,1),splitting,1e-10,1e-12,...
                  'the axial splitting must retain the sign and magnitude of the order contraction');

% Check isotropic trace preservation and axial residual tensor shape
result=test_close(result,'residual coupling trace',trace(J_after),trace(J_before),1e-10,1e-12,...
                  'residual() must preserve the isotropic part of each coupling tensor');
result=test_close(result,'residual coupling xy degeneracy',J_after(1,1),J_after(2,2),1e-12,1e-12,...
                  'residual() must produce an axially symmetric residual tensor');
result=test_close(result,'residual coupling off-diagonal removal',J_after-diag(diag(J_after)),zeros(3),1e-12,1e-12,...
                  'residual() must remove off-diagonal tensor components after weak ordering');

end

% Prepare the one-spin Liouville space
function spin_system=liouville_system()

% Build the common one-spin spherical-tensor Liouville-space system
sys.magnet=14.1;
sys.isotopes={'1H'};
inter.zeeman.scalar={0.0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);
spin_system=assume(spin_system,'nmr');

end

