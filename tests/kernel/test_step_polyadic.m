% Test: kernel/step_polyadic | Polyadic spin exchange
% Tests vector and density matrix propagation when norm probes miss the active
% subspace of a polyadic generator. Syntax:
%
%                    result=test_step_polyadic()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_step_polyadic()

% State the propagation target
result=new_test_result('kernel/step_polyadic',...
                       'Polyadic spin exchange',...
                       'a zero norm estimate must not suppress evolution.');

% Build a two-proton wavefunction basis
sys.magnet=0;
sys.isotopes={'1H','1H'};
inter.zeeman.scalar={0,0};
bas.formalism='zeeman-wavef';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Give the antisymmetric combination eigenvalue two
e2=[0;1;0;0];
e3=[0;0;1;0];
A=(e2-e3)*(e2-e3)';
L=polyadic({{A}});

% A phase reversal of the antisymmetric component exchanges the states
generators={A,L,{L,L},{L,L,L}};
labels={'explicit','constant','linear','quadratic'};
for n=1:numel(generators)

    % Check each representation against the exact final state
    psi=step(spin_system,generators{n},e2,pi/2);
    result=test_close(result,labels{n},psi,e3,1e-12,0,...
                      'the second basis state must evolve into the third');

end

% Exercise the commutator series at the same exchange time
bas.formalism='zeeman-hilb';
sys.tols.small_matrix=4;
spin_system=test_spin_system(sys,inter,bas);
rho=step(spin_system,L,e2*e2',pi/2);
result=test_close(result,'density matrix',rho,e3*e3',1e-12,0,...
                  'the population must transfer to the third basis state');

end

