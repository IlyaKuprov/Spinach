% Test: kernel/respdor | R- and S-RESPDOR echoes
% Tests R- and S-RESPDOR against direct time-dependent propagation
% of a single 13C-14N crystallite. Syntax:
%
%                      result=test_respdor()
%
% Outputs:
%
%    result  - regression result with signed complex echo checks
%
% talos@spindynamics.org

function result=test_respdor()

% Initialise the result for the reference, dephased, and dipole-off checks
result=new_test_result('kernel/respdor','R- and S-RESPDOR echoes',...
                       'Both schedules must agree with a direct Hilbert-space model.');

% Magnetic field and isotopes
sys.magnet=2*pi*600e6/spin('1H');
sys.isotopes={'13C','14N'};

% Tilted carbon-nitrogen dipole
inter.coupling.eigs={[] [1200 1200 -2400]; [] []};
inter.coupling.euler={[] [0.31 0.58 0]; [] []};

% Tilted nitrogen quadrupole
inter.coupling.matrix=cell(2,2);
inter.coupling.matrix{2,2}=eeqq2nqi(36e3,0,1,[-0.28 0.72 0]);

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% MAS rate, rotor axis, and channel offsets
parameters.spins=sys.isotopes;
parameters.rate=10000;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.offset=[270 -750];

% Single crystallite at zero crystal Euler angles
parameters.max_rank=24;
parameters.grid='single_crystal';
parameters.serial=true;

% Gapped, unordered, and repeated counts at fixed saturation RF
parameters.ncycles=[3 0 1 3];
parameters.sat_rf=40e3;

% Retain the active quadrupolar interaction in the dipole-off system
for n=1:2

    % Remove only the heteronuclear dipole for the null
    if n==2
        inter.coupling.eigs{1,2}=[];
        inter.coupling.euler{1,2}=[];
    end

    % Build the coupled or uncoupled carbon-nitrogen pair
    spin_system=test_spin_system(sys,inter,bas);

    % Compare each pulse schedule with its reference and the dipole-off null
    for seq='RS'

        % Select the pulse schedule
        parameters.sequence=seq;

        % Use each schedule's preparation, detection, and echo calibration
        if seq=='R'

            % R echo RF amplitude and irradiation time
            parameters.echo_rf=100e3;
            parameters.sat_time=200e-6;

            % Longitudinal preparation and detection
            parameters.rho0=state(spin_system,'Lz','13C');
            parameters.coil=-coil_state(spin_system,'Lz','13C');

        else

            % S echo RF amplitude and irradiation time
            parameters.echo_rf=80e3;
            parameters.sat_time=100e-6;

            % Transverse preparation and detection
            parameters.rho0=state(spin_system,'Lx','13C');
            parameters.coil=coil_state(spin_system,'L+','13C');

        end

        % Run the public MAS path
        observed=singlerot(spin_system,@respdor,parameters,'nmr');

        % Test the coupled echoes or the dipole-off null
        if n==1

            % Integrate the reference without using the context generator
            reference=direct_echo(parameters);

            % Compare all complex rows to an absolute 2-norm tolerance of 2e-7
            result=test_close(result,[seq ' complex echoes'],...
                              observed,reference,2e-7,0,...
                              'Independent Hilbert-space integration, both RF branches.');

            % Require the coupled echo-difference norm to exceed 1e-3
            result=test_true(result,[seq ' nonzero coupled contrast'],...
                             norm(observed(3,:))>1e-3,...
                             'Irradiation must perturb the coupled echo.');

        else

            % Check for zero S0-S (1e-10) without removing quadrupolar evolution
            result=test_close(result,[seq ' dipole-off null'],observed(3,:),...
                              zeros(size(parameters.ncycles)),1e-10,0,...
                              'A driven but uncoupled spin cannot change the carbon signal.');

        end

    end

end

% Reject a window shorter than the observed-channel inversion
parameters.sat_time=0.25/parameters.echo_rf;
rejected=false;

% Check for the specific timing error on the validation path used by the example
try
    singlerot(spin_system,@respdor,parameters,'nmr');
catch err
    rejected=contains(err.message,'parameters.sat_time must be between');
end

% Require rejection of the short irradiation window
result=test_true(result,'reject short irradiation window',rejected,...
                 'Both branches require a non-negative flank duration.');

end

% Integrate the secular two-spin Hamiltonian in Cartesian coordinates
function curve=direct_echo(parameters)

% Construct elementary spin-1/2 and spin-1 matrices
Ix=kron([0 1; 1 0]/2,eye(3));
Iy=kron([0 -1i; 1i 0]/2,eye(3));
Iz=kron(diag([1 -1])/2,eye(3));
Sx=kron(eye(2),[0 1 0; 1 0 1; 0 1 0]/sqrt(2));
Sz=kron(eye(2),diag([1 0 -1]));

% Express the rotating tensor projections directly in Cartesian geometry
period=1/parameters.rate;
axis_z=[-parameters.axis(1),0,parameters.axis(3)];
axis_proj=@(t,alpha_rad,beta_rad)...
          axis_z*[sin(beta_rad)*cos(alpha_rad-2*pi*t/period);...
                  sin(beta_rad)*sin(alpha_rad-2*pi*t/period);...
                  cos(beta_rad)];

% Dipolar and quadrupolar frequencies in Hz
dip_hz=@(t) -1200*(3*axis_proj(t,0.31,0.58)^2-1);
quad_hz=@(t) 9e3*(3*axis_proj(t,-0.28,0.72)^2-1)/2;

% Time-independent secular interaction operators
dip_op=Iz*Sz;
quad_op=3*Sz^2-2*eye(6);

% Time-dependent secular Hamiltonian in rad/s
offset=parameters.offset(1)*Iz+parameters.offset(2)*Sz;
drift=@(t) 2*pi*(offset+dip_hz(t)*dip_op+quad_hz(t)*quad_op);

% Specify the chronological recoupling events as duration and Cartesian RF
if parameters.sequence=='R'

    % Rotary resonance
    recoupling=[200e-6 10e3 0 0];

    % Longitudinal state and signed receiver
    rho=Iz;
    coil=-Iz;

else

    % R4 and its phase-inverted train at three supercycle phases
    phase=[90 270 90 270 270 90 270 90];
    phase=[phase phase+120 phase+240].';
    recoupling=[repmat(25e-6,24,1) ...
                20e3*cosd(phase) 20e3*sind(phase) zeros(24,1)];

    % Transverse state and complex receiver
    rho=Ix;
    coil=Ix+1i*Iy;

end

% Echo timing for the reference and irradiated branches
width=1/(2*parameters.echo_rf);
flank=(parameters.sat_time-width)/2;
delay=period-parameters.sat_time/2;

% Echo events without quadrupolar irradiation
echo=[delay                  0 0 0;...
      flank                  0 0 0;...
      width parameters.echo_rf 0 0;...
      flank                  0 0 0;...
      delay                  0 0 0];

% Propagators for one recoupling block and the reference echo
block=event_product(recoupling,drift,Ix,Iy,Sx);
echo_ref=event_product(echo,drift,Ix,Iy,Sx);

% Include quadrupolar RF during the central three echo events
echo(2:4,4)=parameters.sat_rf;
echo_on=event_product(echo,drift,Ix,Iy,Sx);

% Initialise both echoes to the zero-count Hilbert overlap
curve=repmat(trace(coil'*rho)/6,2,numel(parameters.ncycles));

% Evaluate direct Hilbert overlaps in the requested order
for n=1:numel(parameters.ncycles)

    % Number of rotor-synchronous blocks in each arm
    count=parameters.ncycles(n);

    % Propagate only non-zero counts
    if count>0

        % Repeated arms use the same unitary on both sides of each echo
        arm_prop=block^count;
        U=arm_prop*echo_ref*arm_prop;
        V=arm_prop*echo_on*arm_prop;

        % Project each propagated density onto the receiver for this schedule
        curve(:,n)=[trace(coil'*U*rho*U'); trace(coil'*V*rho*V')]/6;

    end

end

% Append the signed echo difference
curve=[curve; curve(1,:)-curve(2,:)];

end

% Integrate each constant RF event while the drift varies continuously
function U=event_product(events,drift,Ix,Iy,Sx)

% Initial propagator and time
U=eye(6);
start=0;

% Set tighter ODE tolerances than the coupled-echo comparison tolerance
options=odeset('RelTol',1e-11,'AbsTol',1e-13);

% Accumulate the Hilbert propagator across event boundaries
for n=1:size(events,1)

    % The R window may fill both rotor periods without an outer delay
    if events(n,1)==0
        continue;
    end

    % Event end time in seconds and RF amplitudes converted to rad/s
    stop=start+events(n,1);
    rf=2*pi*(events(n,2)*Ix+events(n,3)*Iy+events(n,4)*Sx);

    % Integrate the propagator; a three-point span suppresses the step history
    rhs=@(t,y) reshape(-1i*(drift(t)+rf)*reshape(y,6,6),36,1);
    [~,samples]=ode113(rhs,[start (start+stop)/2 stop],U(:),options);

    % Carry the final propagator and time into the next event
    U=reshape(samples(end,:),6,6);
    start=stop;

end

end


