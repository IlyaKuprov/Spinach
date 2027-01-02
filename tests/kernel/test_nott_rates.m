% Test: kernel/nott_rates | Nottingham coherence decay rates
% Checks the decay of electron and proton modes in a full basis.
% Syntax:
%
%                       result=test_nott_rates()
%
% Outputs:
%
%     result - checks of the relaxation eigenoperators

function result=test_nott_rates()

% Specify the Nottingham model at zero equilibrium
result=new_test_result('kernel/nott_rates','Nottingham coherence decay rates',...
                       'Nuclear rates must not control electron coherences.');
sys.magnet=3.4;
bas.formalism='sphten-liouv'; bas.approximation={'none'};
inter.relaxation={'nottingham'}; inter.rlx_keep='secular';
inter.equilibrium='zero';
inter.nott_r1e=100; inter.nott_r2e=1000; inter.nott_r1n=2;

% Compare the isolated electron pair with a proton-bearing system
for n=2:3

    % Include the lifetime limit for the proton
    sys.isotopes={'E','E','1H'}; sys.isotopes=sys.isotopes(1:n);
    for k=[1 3 5]

        % Build the relaxation generator
        inter.nott_r2n=k;
        spin_system=assume(test_spin_system(sys,inter,bas),'nmr');
        R=relaxation(spin_system);

        % Both electrons contribute to zero- and double-quantum decay
        modes=[state(spin_system,'L+',1)...
               state(spin_system,{'L+','L-'},{1,2})...
               state(spin_system,{'L+','L+'},{1,2})];
        label=sprintf('%d spins, R2n=%d',n,k);
        result=test_close(result,['electron ' label],R*modes,...
                          -modes*diag([1000 2000 2000]),0,1e-12,...
                          'Each transverse electron contributes one R2e.');

        % Check total transverse and longitudinal proton rates
        if n==3
            modes=[state(spin_system,'L+',3) state(spin_system,'Lz',3)];
            result=test_close(result,['proton ' label],R*modes,...
                              -modes*diag([k 2]),0,1e-12,...
                              'The supplied R2n already includes R1n/2.');
        end

    end

end

end

