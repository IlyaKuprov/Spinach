% Test: kernel/step_polyadic | Polyadic wavefunction propagation
% Tests vector propagation when norm probes miss the active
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
                       'Polyadic wavefunction propagation',...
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

% A genuinely zero generator must still preserve the state
psi=step(spin_system,polyadic({{zeros(4)}}),e2,pi/2);
result=test_close(result,'zero generator',psi,e2,0,0,...
                  'a zero generator leaves the wavefunction unchanged');

end

