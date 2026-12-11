% Test: kernel/relay_echo | SR26 and S3 double-quantum relay echo
% Checks the rotor-synchronised pulse schedules and compares both
% relay echo compilers with chronological matrix exponentials. Syntax:
%
%                    result=test_relay_echo()
%
% Outputs:
%
%    result  - regression test result with explanatory messages
%
% Schedule tolerances follow phase arithmetic and duration summation.
% Echo round-off scales with the state norms and pulse products in both arms.

function result=test_relay_echo()

% Set up the regression
result=new_test_result('kernel/relay_echo',...
                       'SR26 and S3 double-quantum relay echo',...
                       'Check both schedules and compare both arms to matrix exponentials.');

% Two-spin silicon system
sys.magnet=9.4;
sys.isotopes={'29Si','29Si'};
inter.zeeman.scalar={0 0};

% Full Liouville basis for direct reference propagation
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Build the test spin system
spin_system=test_spin_system(sys,inter,bas);

% Two-spin drift generator for the reference and the pulse sequence
H=2*pi*650*operator(spin_system,{'Lz','Lz'},{1,2})+...
  2*pi*170*operator(spin_system,'Lz',1);

% No relaxation or kinetics
R=sparse(size(H,1),size(H,2));
K=R;

% RF generators noncommuting with the drift
Sx=operator(spin_system,'Lx','29Si');
Sy=operator(spin_system,'Ly','29Si');

% Use one rotor point for this isolated sequence check
parameters.rate=10000;
parameters.spc_dim=1;
parameters.spins={'29Si'};
parameters.counts=0:2;

% Prepare longitudinal magnetisation and detect its site difference
parameters.rho0=state(spin_system,'Lz',1);
parameters.coil=coil_state(spin_system,'Lz',1)-coil_state(spin_system,'Lz',2);

% Add positive double-quantum coherence to both states
parameters.rho0=parameters.rho0+state(spin_system,{'L+','L+'},{1,2});
parameters.coil=parameters.coil+coil_state(spin_system,{'L+','L+'},{1,2});

% Generate the SR26 schedule
[phase,rf,width]=rsequence(4,26,11,1,parameters.rate,...
                           '90270_pulse','homo_double_quantum_nupicycle');

% Construct the four reference phase blocks
symmetry_phase=pi*11/26;
block=repmat([symmetry_phase; symmetry_phase+pi;...
             -symmetry_phase; -symmetry_phase+pi],13,1);
ref_phases=[block; -block; pi-block; pi+block];

% Allow for a phase product, a division, two pi shifts, and phasor rounding
phase_tol=5*eps*norm(ref_phases);

% Check the SR26 phases modulo a full turn
result=test_close(result,'SR26 event phasors',exp(1i*phase),...
                  exp(1i*ref_phases),phase_tol,0,...
                  'The phase blocks agree modulo a full turn.');

% Allow for RF division, width scaling, and the final flip-angle product
ref_flips=[pi/2 3*pi/2];
result=test_close(result,'SR26 flip angles',rf*width,ref_flips,...
                  3*eps*norm(ref_flips),0,...
                  'Flip angles alternate between 90 and 270 degrees.');

% S3 phases and their expected signs along y
s3_phase=deg2rad([270 450 270 90 270 90 450 270 450 270 90 270]).';
s3_sign=[-1 1 -1 1 -1 1 1 -1 1 -1 1 -1].';

% Segment flip angles in turns for the total S3 duration check
s3_turns=repmat([1 3/4 1/4],1,4);

% Allow for rounding pi, the degree conversion factor, product, and phasor
phase_tol=4*eps*norm(s3_phase);

% Check the signed y phases
result=test_close(result,'S3 event phasors',exp(1i*s3_phase),1i*s3_sign,...
                  phase_tol,0,...
                  'The source phases follow the specified signed y-axis order.');

% Dot-product round-off at the preparation and receiver scale
overlap_tol=size(H,1)*eps*norm(parameters.rho0)*norm(parameters.coil);

% Compare both compilers with explicit chronological products
for n=1:2

    % Supply the corresponding finite-pulse schedule
    if n==1

        % SR26 sequence parameters
        parameters.sr26=true;
        parameters.phases=phase;
        parameters.rf=rf;
        parameters.widths=width;

        % Repeat the SR26 pair of durations for the reference
        widths=repmat(width,1,numel(phase)/2);

    else

        % Use each S3 composite segment as supplied
        parameters.sr26=false;
        parameters.phases=s3_phase;
        parameters.rf=pi*parameters.rate;
        parameters.widths=2*s3_turns/parameters.rate;

        % Use the supplied durations directly in the reference
        widths=parameters.widths;

    end

    % Allow for n-1 width additions and one multiplication by the rotor rate
    period_tol=numel(widths)*eps(16);

    % Check the common rotor time per arm
    result=test_close(result,'rotor periods per arm',...
                      sum(widths)*parameters.rate,16,period_tol,0,...
                      'Both source schedules span 16 rotor periods.');

    % Start the reference block at the identity
    P=eye(size(H));

    % Compose the block segment by segment without the sequence-specific compilers
    for k=1:numel(widths)
        pulse_phase=parameters.phases(k);
        L=H+parameters.rf*(cos(pulse_phase)*Sx+sin(pulse_phase)*Sy);
        P=expm(full(-1i*widths(k)*L))*P;
    end

    % Set the unfiltered zero-count reference
    ref=zeros(size(parameters.counts));
    ref(1)=parameters.coil'*parameters.rho0;

    % Evaluate both forward arms with selection of both DQ signs between them
    for k=2:numel(ref)
        arm_prop=P^(k-1);
        rho=coherence(spin_system,arm_prop*parameters.rho0,{{'all',[-2 2]}});
        ref(k)=parameters.coil'*(arm_prop*rho);
    end

    % Run the sequence under test
    signal=relay_echo(spin_system,parameters,H,R,K);

    % Count the pulse products and block applications in both arms plus readout
    echo_tol=(2*parameters.counts*(numel(widths)+1)+1)*overlap_tol;

    % Compare the computed complex echo, including the unfiltered zero sample
    result=test_close(result,'relay echo',signal,ref,norm(echo_tol),0,...
                      'The two identical forward arms surround the DQ filter.');

    % Check for a resolvable echo at a non-zero repeat count
    result=test_true(result,'non-zero finite-pulse echo',...
                     any(abs(ref(2:end))>echo_tol(2:end)),...
                     'The reference has a resolvable nonzero repeat signal.');

end

% A zero-only acquisition at the reverse MAS rate still returns the overlap
zero_params=parameters;
zero_params.counts=0;
zero_params.rate=-parameters.rate;
signal=relay_echo(spin_system,zero_params,H,R,K);
result=test_close(result,'zero-only echo',signal,ref(1),0,0,...
                  'With no pulse blocks the receiver sees the initial state.');

% A nonintegral rotor count must be rejected, not rounded
parameters.widths(1)=parameters.widths(1)+1/(2*parameters.rate);
rejected=false;

% Attempt the non-synchronous schedule and accept only the rotor timing refusal
try
    relay_echo(spin_system,parameters,H,R,K);
catch exception
    rejected=contains(exception.message,'integer number of rotor periods');
end

% Check rejection of the half-rotor timing error
result=test_true(result,'non-synchronous block',rejected,...
                 'A half-rotor timing error is rejected before propagation.');

% A stationary rotor has no finite period, even for a zero-count acquisition
zero_params.rate=0;
rejected=false;
try
    relay_echo(spin_system,zero_params,H,R,K);
catch exception
    rejected=contains(exception.message,'parameters.rate');
end

% Check that the zero rate is diagnosed before propagation
result=test_true(result,'zero MAS rate',rejected,...
                 'Rotor synchronisation requires a non-zero rate.');

end


