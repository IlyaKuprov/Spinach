% Test: kernel/grape_gate | Gate fidelity
% Checks gate fidelity and derivatives through the normal objective path. Syntax:
%
%                    result=test_grape_gate()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% Talos <talos@spindynamics.org>

function result=test_grape_gate()

% Announce the test target
fprintf('TESTING: Gate fidelity\n');

% Initialise the test result
result=new_test_result('kernel/grape_gate','Gate fidelity',...
                       'Checks unitary objective and derivatives.');

% One-proton system for two noncommuting controls with unequal dwells
sys.isotopes={'1H'};
sys.magnet=1;

% Hilbert-space basis
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=test_spin_system(sys,struct(),bas);

% Transverse controls and static drift
S=pauli(2);
control.isotopes={'1H'};
control.channels=[1;1];
control.operators={S.x,S.y};
control.drifts={{zeros(2)}};

% Pulse timing and power level
control.pulse_dt=[0.04 0.08 0.06];
control.pwr_levels=1;

% Gate objective and optimiser settings
control.penalties={'none'};
control.p_weights=0;
control.gate_targets={exp(1i*0.7)*eye(2)};
control.method='lbfgs';

% A global phase must not change an identity target
gate_system=optimcon(spin_system,control);
[~,fid]=grape_xy(zeros(2,3),gate_system);

% The trace sums unit phases; squaring doubles its relative roundoff
phase_tol=2*size(control.gate_targets{1},1)*eps();

% Check that the global phase does not change the fidelity
result=test_close(result,'global phase',fid(1),1,phase_tol,0,...
                  'The trace magnitude discards global phase.');

% Compare the full gate against independently ordered dense exponentials
control.drifts={{0.7*S.z}};
target=expm(-1i*0.3*S.y);
control.gate_targets={target};
gate_system=optimcon(spin_system,control);

% Evaluate the waveform with and without derivatives
wave=[3 1 -2;1 -4 2];
[~,fid,grad]=grape_xy(wave,gate_system);
[~,value_only]=grape_xy(wave,gate_system);

% Compare the two objective evaluations
result=test_close(result,'value-only gate',value_only,fid,0,0,...
                  'Streaming and gradient paths must return the same objective.');

% Start the reference propagator at the identity
U=eye(2);

% Chronologically concatenate the slice gates
for n=1:numel(control.pulse_dt)
    H=0.7*S.z+wave(1,n)*S.x+wave(2,n)*S.y;
    U=expm(-1i*H*control.pulse_dt(n))*U;
end

% One dimension-length contraction per dense slice and trace, then a square
fid_tol=2*(numel(control.pulse_dt)+1)*size(target,1)*eps();

% Check the gate fidelity against the reference product
result=test_close(result,'trace overlap',fid(1),...
                  abs(trace(target'*U)/2)^2,2*fid_tol,0,...
                  'The full gate must retain pulse order.');

% Balance centred truncation and roundoff at the waveform scale
direction=sin(wave);
delta=eps()^(1/3)*norm(wave,'fro')/norm(direction,'fro');

% Sample both sides of the waveform along the test direction
[~,fid_plus]=grape_xy(wave+delta*direction,gate_system);
[~,fid_minus]=grape_xy(wave-delta*direction,gate_system);

% The spin-half directional Hamiltonian accumulates this rotation norm
angle_bound=vecnorm(direction)*control.pulse_dt.'/2;

% Add cancellation error and the cubic Taylor remainder of squared overlap
slope_tol=fid_tol/delta+(2*angle_bound)^3*delta^2/6;

% Compare the directional derivative with a centred difference
result=test_close(result,'directional derivative',...
                  sum(grad(:,:,1).*direction,'all'),...
                  (fid_plus(1)-fid_minus(1))/(2*delta),slope_tol,0,...
                  'The suffix and prefix give the trace derivative.');

% Compare neutral settings with the default objective
neutral=control;
neutral.dead_time=0;
neutral.bsiegert=false;

% Evaluate with both physical effects disabled
[~,neutral_fid,neutral_grad]=grape_xy(wave,optimcon(spin_system,neutral));

% Check that explicit defaults preserve fidelity and gradient
result=test_close(result,'neutral gate options',neutral_fid,fid,0,0,...
                  'Disabled options preserve fidelity.');
result=test_close(result,'neutral gate derivative',neutral_grad,grad,0,0,...
                  'Disabled options preserve derivatives.');

% Reject physical settings the gate worker does not propagate
options={'bsiegert','dead_time'};
settings={true,0.2};

% Test each unsupported setting separately
for n=1:numel(options)

    % Exercise both setup and the public objective on stock code
    active=control;
    active.(options{n})=settings{n};

    % Look for the option-specific refusal during setup or evaluation
    refused=false;
    try
        [~,actual]=grape_xy(wave,optimcon(spin_system,active));
        fprintf('Accepted %s; objective change %.12g\n',...
                options{n},actual(1)-fid(1));
    catch err
        refused=strcmp(err.identifier,['Spinach:optimcon:gate_' options{n}]);
    end

    % Confirm that the unsupported setting was rejected
    result=test_true(result,['reject ' options{n}],refused,...
                     'Unsupported physical terms must not be ignored.');

end

% Gate scores are already squared before the ensemble reduction
active=control;
active.gamma_groups=ones(1,numel(control.drifts));
refused=false;
try
    optimcon(spin_system,active);
catch err
    refused=contains(err.message,'control.gamma_groups cannot be used');
end

% Confirm that gate scores are not squared twice
result=test_true(result,'reject grouped gates',refused,...
                 'Gate targets cannot use coherent state grouping.');

% Reject an explicit state fidelity that would otherwise be ignored
control.fidelity='real';

% Check for the square-fidelity diagnostic
refused=false;
try
    optimcon(spin_system,control);
catch err
    refused=strcmp(err.message,'control.fidelity must be square for gate targets.');
end

% Confirm rejection of real fidelity
result=test_true(result,'reject real fidelity',refused,...
                 'Gate mode only supports squared trace overlap.');

% Require an actual unitary with the Hilbert dimension
control.fidelity='square';
targets={eye(3),2*eye(2),ones(2,2,2)};

% Test each malformed target
for n=1:numel(targets)

    % Supply a target with the wrong size, scaling, or number of dimensions
    control.gate_targets=targets(n);

    % Check for the dimension or unitarity diagnostic
    refused=false;
    try
        optimcon(spin_system,control);
    catch err
        refused=strcmp(err.message,...
                       'each gate target must be unitary and match the Hilbert dimension.');
    end

    % Confirm rejection of this target
    result=test_true(result,sprintf('reject target %d',n),refused,...
                     'Gate targets must be square unitaries at the Hilbert dimension.');

end

end

