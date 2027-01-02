% Test: kernel/pair_traces | Concentration of selected spin populations
% Checks absolute traces in a mixture with spectators. Syntax:
%
%                   result=test_pair_traces()
%
% Outputs:
%
%    result - regression checks for the density-matrix formalisms

function result=test_pair_traces()

% State the physical reference
result=new_test_result('kernel/pair_traces','Concentration of selected spin populations',...
                       'Each preparation carries the host concentration exactly once.');

% Include a triplet spectator, an empty pair, and a spin-free pool
sys.magnet=0;
sys.isotopes={'1H','1H','E3','1H','1H','1H','1H','1H','1H'};
inter.chem.parts={1:3,4:7,8:9,[]};
inter.chem.concs=[0.7 0.3 0 0.2];
bas.approximation={'none','none','none','none'};
for f={'sphten-liouv','zeeman-liouv','zeeman-hilb'}

    % Compare each pair population with the same physical trace
    bas.formalism=f{1};
    s=test_spin_system(sys,inter,bas);
    [up,mid,down]=triplet(s,1,2);
    states={singlet(s,1,2),up,mid,down,zftrip(s,diag([2 1 -3]),[0.2 0.3 0.5],eye(3),0,3)};
    for n=1:numel(states)
        result=test_close(result,[f{1} ' population ' int2str(n)],chem_concs(s,states{n}),[0.7 0 0 0],1e-12,0,...
                          'a maximally mixed spectator must not multiply or dilute the host concentration');
    end

    % Check the product of two singlets and a zero-concentration host
    rho=four_spin_states(s,4:7,'S(x)S')+singlet(s,8,9);
    result=test_close(result,[f{1} ' product'],chem_concs(s,rho),[0 0.3 0 0],1e-12,0,...
                      'a four-spin preparation has one concentration factor and an empty host contributes nothing');

end

end

