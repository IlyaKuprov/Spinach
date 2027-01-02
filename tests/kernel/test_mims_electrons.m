% Test: kernel/mims_electrons | Mims ENDOR electron selection
% Checks electron site selection in both ideal microwave sequences. Syntax:
%
%                    result=test_mims_electrons()
%
% Outputs:
%
%     result - scalar Spinach regression-test result structure
%
% A spin-one electron gives a transverse echo even without free evolution.
% Its proton neighbour is never a valid microwave target, alone or in a list.
%
% talos@spindynamics.org

function result=test_mims_electrons()

% Couple neither spin and suppress free evolution
result=new_test_result('kernel/mims_electrons','Mims ENDOR electron selection',...
                       'Only electron sites may supply the microwave operators.');
sys.isotopes={'E3','1H'};
sys.magnet=3.35;
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,struct(),bas);
H=sparse(36,36);

% Use an empty RF grid to isolate selection from nuclear pulse propagation
parameters.spins={'E3'};
parameters.electrons=1;
parameters.nuclei=2;
parameters.tau=200e-9;
parameters.n_dur=50e-6;
parameters.nsteps=2;
parameters.n_frq=[];
parameters.n_rnk=1;
parameters.rf_b1_field=0;

% Confirm that a higher multiplicity electron passes both checks
echo=endor_mims_echo(spin_system,parameters,H,H,H);
spec=endor_mims_ideal(spin_system,parameters,H,H,H);
result=test_true(result,'spin-one electron',all(abs(echo)>0)&&isempty(spec),...
                 'The echo is non-zero and the RF grid is empty.');

% Demand a selection error rather than a downstream indexing failure
for sequence={@endor_mims_echo,@endor_mims_ideal}
    for sites={2,[1 2],0,3}

        % Exercise the public entry point
        parameters.electrons=sites{1};
        rejected=false;
        try
            sequence{1}(spin_system,parameters,H,H,H);
        catch err
            rejected=contains(err.message,'parameters.electrons');
        end

        % Record each site list separately
        label=[func2str(sequence{1}) ' ' mat2str(sites{1})];
        result=test_true(result,label,rejected,'Every index must identify an electron.');

    end
end

end

