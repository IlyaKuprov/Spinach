% Test: optimcon/hades_coords | Basis and phase search coordinates
% Checks expanded Cartesian overlaps and physical power at the value-only phase distortion. Syntax:
%
%    result=test_hades_coords()
%
% Outputs:
%
%    result - registered test result with numerical checks

function result=test_hades_coords()

% Preserve the caller's random stream
saved=rng;
restore=onCleanup(@()rng(saved));

% Register the regression
result=new_test_result('optimcon/hades_coords',...
                       'Basis and phase search coordinates',...
                       'Checks expanded Cartesian overlaps and physical power at the value-only phase distortion.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Expand two orthonormal waveform coefficients onto three slices
control.pulse_dt=[0.2 0.3 0.5];
control.basis=[1 1 0; 0 0 sqrt(2)]/sqrt(2);
control.max_iter=2;
system=optimcon(spin_system,control);
rng(71,'twister');
[x,data]=fmaxnewton(system,@grape_xy,[0.1 0.2]);
system.control.basis=[];
[~,ref]=grape_xy(x*control.basis,system);
result=test_close(result,'basis overlap',data.fx_sep_pen,ref,1e-12,0,'expanded Cartesian pulse');
result=test_true(result,'basis shape',isequal(size(x),[1 2]),'one row of coefficients');

% Run the fixed-amplitude phase parameterisation with a physical amplitude witness
control=rmfield(control,'basis');
S=pauli(2);
control.operators={S.x,S.y};
control.channels=[1 1];
control.pwr_levels=3;
control.amplitudes=[0.2 0.4 0.6];
control.distortion={@physical_field};
system=optimcon(spin_system,control);
rng(71,'twister');
[x,data]=fmaxnewton(system,@grape_phase,[0.3 0.4 0.5]);

% Reject both square and reduced Cartesian bases in phase coordinates
mixing=[1 1 0; 1 -1 0; 0 0 sqrt(2)]/sqrt(2);
for n=[1 3]

    % Check the phase-specific diagnostic
    system.control.basis=mixing(1:n,:);
    rejected=false;
    try
        [~,~]=grape_phase(x,system);
    catch err
        rejected=contains(err.message,'control.basis');
    end
    result=test_true(result,'phase basis',rejected,'fixed amplitudes require time samples');

end

% Restore the time-domain representation
system.control.basis=[];

% Apply the calibrated gain explicitly in the independent Cartesian reference
system.control.distortion={@no_dist};
waveform=2*[cos(x); sin(x)].*control.amplitudes;
[~,ref]=grape_xy(waveform,system);
result=test_close(result,'phase overlap',data.fx_sep_pen,ref,1e-12,0,'physical Cartesian pulse');
result=test_true(result,'phase shape',isequal(size(x),[1 3]),'one row of phases');

end

% Accept only physical XY amplitudes and expose no Jacobian output
function w=physical_field(w)

% Every phase rotation preserves the calibrated amplitude envelope
assert(norm(vecnorm(w,2)-3*[0.2 0.4 0.6],2)<1e-12,'distortion received incorrect power');
w=2*w;

end

