% Test: kernel/sat_transfer | Frequency-selective saturation during exchange
% Two equal-shift pools with identical isotropic relaxation: chemical
% transfer and rotation commute, so the receiver signal is the product
% of the transition probability and a detuned, damped Rabi oscillation.
% Checks both Liouville representations. Syntax:
%
%                     result=test_sat_transfer()
%
% Outputs:
%
%    result - regression test results
%
% talos@spindynamics.org

function result=test_sat_transfer()

% Test record
result=new_test_result('kernel/sat_transfer','CW saturation transfer',...
                       'Compare the exchange and spin-rotation factors with the analytical solution.');

% Two copies of one proton with unequal forward and reverse rates
sys.magnet=11.7;
sys.isotopes={'1H','1H'};
shift=hz2ppm(100,sys.magnet,'1H');
inter.zeeman.scalar={shift,shift};
inter.chem.parts={1,2};
inter.chem.concs=[0.8 0.2];
inter.chem.reactions={struct('reactants',1,'products',2,'matching',[1 2],'rate',2),...
                      struct('reactants',2,'products',1,'matching',[2 1],'rate',8)};

% Isotropic relaxation factors out of the rotations
inter.relaxation={'damp'};
inter.damp_rate=1.7;
inter.equilibrium='zero';
inter.rlx_keep='labframe';
bas.approximation={'none','none'};

% Test the resonance sign, RF-off reference, and a detuned pulse
parameters.spins={'1H'};
parameters.sat_frq=[-100;0;100];
parameters.irr_powers=[0 25];
duration=0.02;
detuning=parameters.sat_frq-100;
field=hypot(detuning,parameters.irr_powers(2));
rotation=ones(numel(detuning),2);
rotation(:,2)=1-2*(parameters.irr_powers(2)*sin(pi*field*duration)./field).^2;
transfer=0.2*(1-exp(-10*duration));
expected=transfer*exp(-1.7*duration)*rotation;

% Propagate from the major pool and detect only the minor pool
formalisms={'sphten-liouv','zeeman-liouv'};
for k=1:numel(formalisms)

    % Compile the model in the selected representation
    bas.formalism=formalisms{k};
    spin_system=test_spin_system(sys,inter,bas);
    parameters.rho0=state(spin_system,'Lz',1);
    parameters.coil=coil_state(spin_system,'Lz',2);
    initial=coil_state(spin_system,'Lz',1)'*parameters.rho0;

    % Compare phase, amplitude, concentration weighting, and offset ordering
    parameters.pulse_dur=duration;
    signal=liquid(spin_system,@sat_transfer,parameters,'nmr');
    result=test_close(result,formalisms{k},signal/initial,expected,1e-8,1e-8,...
                      'Two-site exchange must factor from an identical rotation and decay in both pools.');

    % Zero irradiation time must preserve the prepared spin order
    parameters.coil=coil_state(spin_system,'Lz',1);
    parameters.pulse_dur=0;
    signal=liquid(spin_system,@sat_transfer,parameters,'nmr');
    result=test_close(result,[formalisms{k} ' zero duration'],signal/initial,ones(size(signal)),...
                      1e-12,1e-12,'The pulse propagator at zero duration is the identity.');

end

% Collective rotation commutes with isotropic coupling in this homonuclear chain
sys.isotopes={'1H','1H','1H','1H'};
sys.tols.krylov_tol=1;
coupled.zeeman.scalar={0,0,0,0};
coupled.coupling.scalar=cell(4);
coupled.coupling.scalar{1,2}=11;
coupled.coupling.scalar{2,3}=-7;
coupled.coupling.scalar{3,4}=5;
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,coupled,bas);

% Exercise the state-action path above the default small-matrix limit
parameters.rho0=state(spin_system,'Lz','1H');
parameters.coil=coil_state(spin_system,'Lz','1H');
parameters.sat_frq=0;
parameters.pulse_dur=duration;
signal=liquid(spin_system,@sat_transfer,parameters,'nmr');
expected=cos(2*pi*parameters.irr_powers*duration);
result=test_close(result,'four-spin state action',signal/(parameters.coil'*parameters.rho0),...
                  expected,1e-8,1e-8,'Collective rotation must retain the analytic nutation signal.');

end


