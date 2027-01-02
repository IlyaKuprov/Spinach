% Test: kernel/solid_effect | Solid-effect trajectory detection
% Compare longitudinal signals with projections of the state trajectory
% for axial and isotropic electron g tensors at zero microwave power.
% Check that an absent spin pair gives zero steady-state signal.
% Syntax:
%
%                       result=test_solid_effect()
%
% Outputs:
%
%     result - electron and proton polarisation checks

function result=test_solid_effect()

% Compare both sampled modes at the same orientation
result=new_test_result('kernel/solid_effect','Solid-effect trajectory detection',...
                       'Both modes must relax towards the same thermal state.');

% Specify an electron and a proton with longitudinal relaxation
sys.magnet=1;
sys.isotopes={'E','1H'};
inter.relaxation={'t1_t2'};
inter.r1_rates={10,1};
inter.r2_rates={20,2};
inter.rlx_keep='secular';
inter.equilibrium='zero';
inter.temperature=298;
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Follow the undriven spin pair for one electron relaxation time
parameters.mw_pwr=0;
parameters.nuclear_frq=spin('1H')*sys.magnet;
parameters.theory='exact';
parameters.time_step=0.01;
parameters.n_steps=10;

% Use an isotropic control with the same mean g value
tensors={diag([2 2 2.3]),2.1*eye(3)};
labels={'axial g','isotropic g'};
for n=1:2

    % Detect longitudinal polarisation on both spins
    inter.zeeman.matrix={tensors{n},[]};
    spin_system=test_spin_system(sys,inter,bas);
    parameters.coil=[coil_state(spin_system,'Lz',1) coil_state(spin_system,'Lz',2)];

    % Compare the detected signals with the projected trajectory
    parameters.calc_type='time_dependence';
    signal=solid_effect(spin_system,parameters);
    parameters.calc_type='trajectory';
    trajectory=solid_effect(spin_system,parameters);
    result=test_close(result,labels{n},parameters.coil'*trajectory,signal,1e-10,0,...
                      'Detection must not change the relaxation target.');

end

% An absent spin pair has no signal even under irradiation
inter=struct();
inter.chem.parts={1:2};
inter.chem.concs=0;
inter.temperature=298;
inter.relaxation={'damp'};
inter.damp_rate=10;
inter.equilibrium='zero';
inter.rlx_keep='labframe';
parameters.calc_type='steady_state';
parameters.mw_pwr=2*pi*1e6;
for f={'sphten-liouv','zeeman-liouv'}

    % Use an unweighted receiver to check the zero population limit
    bas.formalism=f{1};
    spin_system=test_spin_system(sys,inter,bas);
    parameters.coil=coil_state(spin_system,'Lz','1H');
    signal=solid_effect(spin_system,parameters);
    result=test_close(result,f{1},signal,0,0,0,...
                      'Zero concentration must give zero steady-state polarisation.');

    % Default detection includes both the electron and the proton
    signal=solid_effect(spin_system,rmfield(parameters,'coil'));
    result=test_close(result,[f{1} ' default coils'],signal,zeros(2,1),0,0,...
                      'Each default channel must survive as an exact zero.');

end

end

