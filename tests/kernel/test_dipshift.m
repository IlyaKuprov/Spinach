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
    result=test_close(result,labels{n},curves(n,:),overlap*ref,1e-9,1e-9,...
                      'DIPSHIFT must preserve the signed complex echo.');

end

% Shrink the X,Y pulse width at fixed flip angle
parameters.pulse_width=5e-10;
short_curve=singlerot(spin_system,@dipshift,parameters,'nmr');

% Compare with the matched ideal X,Y schedule
result=test_close(result,'matched zero-width limit',short_curve,curves(3,:),...
                  1e-9,1e-4,...
                  'Short X,Y pulses must approach the X,Y ideal schedule.');

% Distinguish the two ideal pulse schedules
result=test_true(result,'distinct hard schedules',...
                 norm(curves(1,:)-curves(3,:))>0.01,...
                 'X-only is not the zero-width reference for the X,Y train.');

% Rebuild the dipole-free pair without its scalar coupling
inter.coupling.scalar={[] []; [] []};
spin_system=test_spin_system(sys,inter,bas);

% Set finite pulses on resonance
parameters.offset=[0 0];
parameters.pulse_width=5e-6;

% Simulate the uncoupled echo
null_curve=singlerot(spin_system,@dipshift,parameters,'nmr');

% Check the on-resonance negative echo
result=test_close(result,'uncoupled echo',null_curve,...
                  -overlap*ones(size(null_curve)),1e-9,1e-9,...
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
iy=kron(Y,eye(2));
sy=kron(eye(2),Y);

% Rotor timing and pulse width
period=1/parameters.rate;
width=parameters.pulse_width;
quarter=period/4;
half=period/2;

% Free evolution under the drift Hamiltonian
exp_drift=@(delay)expm(-1i*H*delay);

% Exponentiate the integrated pulse Hamiltonians
pulse_x=expm(-1i*(pi*ix+H*width));
pulse_y=expm(-1i*(pi*iy+H*width));
pulse_echo=expm(-1i*(pi*(ix+sy)+H*width));

% Flank the simultaneous echo pulse with equal free delays
echo_delay=exp_drift(period-width/2);
echo=echo_delay*pulse_echo*echo_delay;

% Preallocate the reference echoes
signal=complex(zeros(size(parameters.time_shift)));

% Apply each arm schedule chronologically from the right
for n=1:numel(signal)

    % Pulse displacement for this echo
    shift=parameters.time_shift(n);

    % Construct the arms from their separate delays and pulses
    if parameters.xy_block

        % Build the X,Y block with equal delays at its edges
        quarter_delay=exp_drift(quarter-width/2);
        block=quarter_delay*pulse_y*quarter_delay^2*pulse_x*quarter_delay;

        % Free delays on either side of the X,Y block
        out_delay=exp_drift(shift+quarter);
        in_delay=exp_drift(half-shift+quarter);

        % Exchange the flanking delays in the second arm
        first_arm=in_delay*block*out_delay;
        second_arm=out_delay*block*in_delay;

    else

        % Free delays for the X-only arms
        out_delay=exp_drift(shift);
        in_delay=exp_drift(half-shift);
        half_delay=exp_drift(half);

        % Reverse the order of delays and the X pulse in the second arm
        first_arm=in_delay*pulse_x*half_delay*out_delay;
        second_arm=out_delay*half_delay*pulse_x*in_delay;

    end

    % Compose the complete propagator
    U=second_arm*echo*first_arm;

    % Detect after density-matrix evolution and normalise by the initial overlap
    signal(n)=trace(coil'*U*rho0*U')/trace(coil'*rho0);

end

end


