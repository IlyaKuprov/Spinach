% Test: kernel/symmetry_closure | Exchange closure of filtered bases
% Checks longitudinal filtering of equivalent protons. Syntax:
%
%                   result=test_symmetry_closure()
%
% Outputs:
%
%    result - rejection and projector orthogonality checks
%
% talos@spindynamics.org

function result=test_symmetry_closure()

% Set up equivalent protons with a symmetric longitudinal basis
result=new_test_result('kernel/symmetry_closure','Exchange closure of filtered bases',...
                       'spin exchange must preserve the retained tensor products.');
sys.magnet=9.4;
sys.isotopes={'1H','1H'};
inter.zeeman.scalar={0,0};
inter.coupling.scalar={0,10;10,0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
bas.sym_group={{'S2'}};
bas.sym_spins={{[1 2]}};
bas.longitudinal={{[1 2]}};
spin_system=test_spin_system(sys,inter,bas);

% Expect the unit state, total polarisation, and two-spin order
Q=spin_system.bas.sym_fact(1).irr_projectors{1};
result=test_close(result,'symmetric sector',Q'*Q,eye(3),1e-12,0,...
                  'the three symmetric columns must be orthonormal');

% Restrict only the first proton and request each projector mode
bas.longitudinal={{1}};
for n=1:2

    % Start with the default fully symmetric sector
    if n==2
        bas.sym_a1g_only={false};
    end

    % Require rejection before constructing the projectors
    rejected=false;
    try
        basis(spin_system,bas);
    catch err
        rejected=contains(err.message,'not closed under the requested permutation');
    end
    result=test_true(result,['asymmetric filter, mode ' int2str(n)],rejected,...
                     'exchange would introduce excluded transverse states');

end

end

