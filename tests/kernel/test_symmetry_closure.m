% Test: kernel/symmetry_closure | Exchange closure of filtered bases
% Checks reduction options for equivalent protons. Syntax:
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
bas.longitudinal={{1,2}};
spin_system=test_spin_system(sys,inter,bas);

% Expect the unit state, total polarisation, and two-spin order
Q=spin_system.bas.sym_fact(1).irr_projectors{1};
result=test_close(result,'symmetric sector',Q'*Q,eye(3),1e-12,0,...
                  'the three symmetric columns must be orthonormal');

% A closed set of manual rows need not be invariant row by row
bas.longitudinal={{'1H'}};
bas.manual={logical(eye(2))};
bas.zero_quantum={{[1 2]}};
basis(spin_system,bas);

% Each spin-selective option must respect exchange before basis assembly
fields={'longitudinal','zero_quantum','manual'};
values={{1},{1},[true false]};
for n=1:numel(fields)

    % Break one reduction rule at a time
    trial=bas;
    trial.(fields{n})=values(n);
    rejected=false;
    try
        basis(spin_system,trial);
    catch err
        rejected=startsWith(err.identifier,'Spinach:basis:asymmetric')&&...
                 strcmp(err.stack(1).name,'grumble_local');
    end
    result=test_true(result,fields{n},rejected,...
                     'the local grumbler must reject asymmetric options');

end

end

