% Test: kernel/damp_irreps | Unit state in converted symmetry sectors
% Checks trace conservation for two equivalent protons. Syntax:
%
%                   result=test_damp_irreps()
%
% Outputs:
%
%    result - checks of the identity and triplet projector after
%             one second of scalar damping at one inverse second
%
% talos@spindynamics.org

function result=test_damp_irreps()

% State the physical invariant
result=new_test_result('kernel/damp_irreps','Unit state in converted symmetry sectors',...
                       'converted damping must preserve the full unit state.');

% Specify two equivalent protons with scalar damping
sys.magnet=9.4; sys.isotopes={'1H','1H'}; sys.output='hush';
sys.parallel={'processes',1}; sys.parprops={}; sys.disable={'hygiene'};
inter.zeeman.scalar={0,0}; inter.relaxation={'damp'}; inter.damp_rate=1;
inter.rlx_keep='labframe'; inter.equilibrium='zero';
bas.formalism='zeeman-hilb'; bas.approximation={'none'};
bas.sym_group={{'S2'}}; bas.sym_spins={{[1 2]}};

% Form the identity and the complement of the singlet projector
I=eye(4); singlet=[0;1;-1;0]/sqrt(2); T=I-singlet*singlet';
parameters.rho0=[I T];

% Compare complete and truncated Hilbert decompositions
for a=[false true]

    % Convert the physical damping operator and both initial states
    bas.sym_a1g_only={a};
    spin_system=assume(basis(create(sys,inter),bas),'nmr');
    R=relaxation(spin_system);
    [converted,params,~,R]=sim2liouv(spin_system,parameters,[],R,[]);

    % Only the traceless part of each state should decay
    rho=evolution(converted,1i*R,[],params.rho0,1,1,'final');
    result=test_close(result,['identity, A1g only: ' num2str(a)],rho(:,1),I(:),1e-10,1e-10,...
                      'the identity must be stationary');
    result=test_close(result,['triplet, A1g only: ' num2str(a)],rho(:,2),...
                      3*I(:)/4+exp(-1)*(T(:)-3*I(:)/4),1e-10,1e-10,...
                      'triplet population must feed the singlet without losing trace');

end

% Without damping the triplet block is closed
converted=sim2liouv(spin_system,parameters,[],sparse(4,4),[]);
result=test_true(result,'undamped triplet',converted.bas.sym_fact.irr_dimensions==9,...
                 'zero damping must retain the nine triplet coordinates');

end

