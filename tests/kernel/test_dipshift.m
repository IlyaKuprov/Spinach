% Test: kernel/dipshift | DIPSHIFT echoes
% Tests DIPSHIFT echo timing, simultaneous RF, and the matched
% zero-width limit. A separate dense two-spin calculation checks timing. Syntax:
%
%                    result=test_dipshift()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_dipshift()

% Spin pair
sys.magnet=2*pi*400e6/spin('1H');
sys.isotopes={'1H','13C'};

% Scalar coupling
inter.coupling.scalar={[] 7800; [] []};

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Build the coupled pair
spin_system=test_spin_system(sys,inter,bas);

% Channel offsets make finite RF phase-sensitive
parameters.spins=sys.isotopes;
parameters.offset=[1100 -2300];

% Single-crystal rotor parameters
parameters.rate=6000;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.max_rank=2;
parameters.grid='single_crystal';
parameters.serial=true;

% Pulse shifts in seconds
parameters.time_shift=[0 0.13 0.37 0.5]/parameters.rate;

% Carbon preparation and complex detection
parameters.rho0=state(spin_system,'Lx','13C');
parameters.coil=coil_state(spin_system,'L+','13C');

% Initialise the test result
result=new_test_result('kernel/dipshift','DIPSHIFT echoes',...
                       'Pulse timing and complex detection under singlerot.');

% Pulse widths for the ideal, finite, and touching-edge schedules
widths=[0 5e-6 0 0.5/parameters.rate];
labels={'X-only','finite X,Y','zero-width X,Y','touching X,Y'};

% Preallocate the echo curves
curves=complex(zeros(numel(widths),numel(parameters.time_shift)));

% Initial detection overlap
overlap=parameters.coil'*parameters.rho0;

% Bound the spin drift by the offset and weak-coupling spectral widths
drift_rate=2*pi*(sum(abs(parameters.offset))+abs(inter.coupling.scalar{1,2})/2);

% Six rotor periods and six pi flips bound the integrated generator norm
total_angle=6*(2*pi*parameters.max_rank+drift_rate/parameters.rate+pi);

% Allow lifted-state round-off over five pulses and six free intervals
state_dim=(2*parameters.max_rank+1)*numel(parameters.rho0);
echo_scale=abs(overlap)*sqrt(numel(parameters.time_shift));
echo_tol=(11+total_angle)*state_dim*eps*echo_scale;

% Compare pulse timing and touching edges to dense propagation
for n=1:numel(widths)

    % Select the pulse width and arm schedule
    parameters.pulse_width=widths(n);
    parameters.xy_block=(n~=1);

    % Compute the echo through the production context
    curves(n,:)=singlerot(spin_system,@dipshift,parameters,'nmr');

    % Use a direct four-level calculation with the literal delay arms
    ref=dense_echo(parameters,inter.coupling.scalar{1,2});

    % Scale the dense reference by the prepared-state overlap for comparison
    result=test_close(result,labels{n},curves(n,:),overlap*ref,echo_tol,0,...
                      'DIPSHIFT must preserve the signed complex echo.');

end

% Set the pulse drift phase midway between round-off and unity on a log scale
parameters.xy_block=true;
parameters.pulse_width=sqrt(eps)/drift_rate;
short_curve=singlerot(spin_system,@dipshift,parameters,'nmr');

% Bound drift during five pulses and the five free intervals they replace
short_tol=10*parameters.pulse_width*drift_rate*sqrt(numel(short_curve))*...
          norm(parameters.rho0)*norm(parameters.coil)+2*echo_tol;

% Compare with the matched ideal X,Y schedule
result=test_close(result,'matched zero-width limit',short_curve,curves(3,:),...
                  short_tol,0,...
                  'Short X,Y pulses must approach the X,Y ideal schedule.');

% Resolve the two ideal schedules beyond the sum of their round-off budgets
result=test_true(result,'distinct hard schedules',...
                 norm(curves(1,:)-curves(3,:))>2*echo_tol,...
                 'X-only is not the zero-width reference for the X,Y train.');

% Rebuild the dipole-free pair without its scalar coupling
inter.coupling.scalar={[] []; [] []};
spin_system=test_spin_system(sys,inter,bas);

% Set finite X,Y pulses on resonance
parameters.xy_block=true;
parameters.offset=[0 0];
parameters.pulse_width=5e-6;

% Simulate the uncoupled echo
null_curve=singlerot(spin_system,@dipshift,parameters,'nmr');

% Check the on-resonance negative echo
result=test_close(result,'uncoupled echo',null_curve,...
                  -overlap*ones(size(null_curve)),echo_tol,0,...
                  'An observed-channel Y pi pulse sends Lx to minus Lx.');

end

% Evaluate separate arm delays using spin-half matrices and dense exponentials
function signal=dense_echo(parameters,coupling)

% Cartesian spin-half matrices
X=[0 1; 1 0]/2;
Y=[0 -1i; 1i 0]/2;
Z=diag([1 -1])/2;

% Construct the carrier-offset and weak-coupling Hamiltonian
iz=kron(Z,eye(2));
sz=kron(eye(2),Z);
H=2*pi*(coupling*iz*sz+parameters.offset(1)*iz+parameters.offset(2)*sz);

% Preparation and detection on the observed spin
rho0=kron(eye(2),X);
coil=kron(eye(2),X+1i*Y);

% RF generators for the recoupled and observed spins
ix=kron(X,eye(2));
sy=kron(eye(2),Y);

% Rotor timing and pulse width
period=1/parameters.rate;
width=parameters.pulse_width;
half=period/2;

% Free evolution under the drift Hamiltonian
exp_drift=@(delay)expm(-1i*H*delay);

% Exponentiate the integrated X and echo pulse Hamiltonians
pulse_x=expm(-1i*(pi*ix+H*width));
pulse_echo=expm(-1i*(pi*(ix+sy)+H*width));

% Flank the simultaneous echo pulse with equal free delays
echo_delay=exp_drift(period-width/2);
echo=echo_delay*pulse_echo*echo_delay;

% Form the shift-independent recoupling blocks for both arms
if parameters.xy_block

    % Exponentiate the recoupled-channel Y pulse
    iy=kron(Y,eye(2));
    pulse_y=expm(-1i*(pi*iy+H*width));

    % Both arms share the X,Y block with equal delays at its edges
    edge_time=period/4;
    quarter_delay=exp_drift(edge_time-width/2);
    first_block=quarter_delay*pulse_y*quarter_delay^2*pulse_x*quarter_delay;
    second_block=first_block;

else

    % The fixed half-rotor delay precedes X in the first arm and follows it next
    edge_time=0;
    half_delay=exp_drift(half);
    first_block=pulse_x*half_delay;
    second_block=half_delay*pulse_x;

end

% Preallocate the reference echoes
signal=complex(zeros(size(parameters.time_shift)));

% Apply each arm schedule chronologically from the right
for n=1:numel(signal)

    % Compute the shift-dependent free delays
    shift=parameters.time_shift(n);
    out_delay=exp_drift(shift+edge_time);
    in_delay=exp_drift(half-shift+edge_time);

    % Exchange the flanking delays in the second arm
    first_arm=in_delay*first_block*out_delay;
    second_arm=out_delay*second_block*in_delay;

    % Compose the complete propagator
    U=second_arm*echo*first_arm;

    % Detect after density-matrix evolution and normalise by the initial overlap
    signal(n)=trace(coil'*U*rho0*U')/trace(coil'*rho0);

end

end


