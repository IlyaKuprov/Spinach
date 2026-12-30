% Test: kernel/press_profile | Concentration scaling of the 1D PRESS profile
% Checks longitudinal readout without RF excitation. Syntax:
%
%                 result=test_press_profile()
%
% Outputs:
%
%    result - voxel-wise comparisons in both Liouville formalisms

function result=test_press_profile()

% A longitudinal gradient commutes with the initial proton magnetisation
result=new_test_result('kernel/press_profile','Concentration scaling of the 1D PRESS profile',...
                       'Without RF, each voxel retains the initial longitudinal magnetisation.');
sys.magnet=3;
sys.isotopes={'1H'};
inter.chem.parts={1};
bas.approximation={'none'};

% Slice selection with the RF switched off
parameters.spins={'1H'};
parameters.offset=0;
parameters.ss_grad_amp=30e-3;
parameters.rf_phi=pi/2;
parameters.rf_frq_list=0;
parameters.rf_amp_list=0;
parameters.rf_dur_list=50e-6;
parameters.max_rank=2;

% Uniform sample without relaxation
parameters.dims=0.30;
parameters.npts=12;
parameters.deriv={'period',3};
parameters.rlx_ph={zeros(parameters.npts,1)};
parameters.rho0_ph={ones(parameters.npts,1)};
parameters.coil_ph={ones(parameters.npts,1)};

% Compare with the unweighted longitudinal norm in each representation
for f={'sphten-liouv','zeeman-liouv'}

    % Select the representation
    bas.formalism=f{1};
    for c=[1 0.5]

        % Prepare a single substance at the specified concentration
        inter.chem.concs=c;
        spin_system=test_spin_system(sys,inter,bas);
        parameters.rlx_op={relaxation(spin_system)};
        parameters.rho0_st={state(spin_system,'Lz','1H')};
        parameters.coil_st={coil_state(spin_system,'L+','1H')};

        % Check the whole profile to numerical precision
        profile=imaging(spin_system,@press_voxel_1d,parameters);
        coil=coil_state(spin_system,'Lz','1H');
        target=c*(coil'*coil)*ones(parameters.npts,1);
        result=test_close(result,sprintf('%s c=%g',f{1},c),profile,target,0,1e-12,...
                          'concentration enters preparation only');

    end

end

end

