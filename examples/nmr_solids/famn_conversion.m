% Finite-pulse 17O triple-quantum to central-transition conversion.
% Compares alternating-phase trains tuned for signed transfer or for
% transfer per unit time, using a small design and hold-out ensemble.
% This is a discrete design demonstration, not a powder convergence test.
%
% talos@spindynamics.org

function famn_conversion()

% Magnetic field and isotope
sys.magnet=2*pi*800e6/spin('1H');
sys.isotopes={'17O'};
[~,mult]=spin(sys.isotopes{1});
nuc_spin=(mult-1)/2;

% Parallel pool
sys.parallel={'processes',1};

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Rotor parameters
parameters.rate=20e3;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.max_rank=8;

% Transmitter and reference frames
parameters.spins={'17O'};
parameters.offset=0;
parameters.rframes={{'17O',2}};
parameters.masframe='rotor';

% Set the RF amplitude and discrete pulse duration grid
rf_amp=2*pi*140e3;
dwell=0.05e-6;
pulse_ticks=round(0.2e-6/dwell):round(3e-6/dwell);

% Pulse count and seed duration
pulse_count=6;
seed_tick=round(1e-6/dwell);

% Number of ticks per rotor turn and in the longest allowed train
rotor_ticks=round(1/(parameters.rate*dwell));
train_ticks=pulse_count*pulse_ticks(end);

% Build a distinct hold-out set by changing both coupling and orientation
cq_hz=[7.1 7.1 6.8 7.4]*1e6;
eta=0.6;
angles=[0.2 0.7 0.4; 1.2 1.4 2.3; 0.9 1.1 0.5; 2.5 0.8 1.5];

% Allocate storage for the ensemble propagators
prefix=cell(1,numel(cq_hz));

% Build the pulse propagators for each ensemble member
for n=1:numel(cq_hz)

    % Quadrupolar coupling tensor
    inter.coupling.matrix={eeqq2nqi(cq_hz(n),eta,nuc_spin,[0 0 0])};

    % Spinach housekeeping
    spin_system=basis(create(sys,inter),bas);

    % Native rotor Hamiltonian at this orientation
    parameters.orientation=angles(n,:);
    stack=rotor_stack(spin_system,parameters,'labframe');
    stack=cellfun(@full,stack,'UniformOutput',false);

    % Interpolate the native rotor Hamiltonian onto the pulse time grid
    drift=interpft(cat(3,stack{:}),rotor_ticks,3);

    % RF Hamiltonian
    rf=rf_amp*full(operator(spin_system,'Lx',1));

    % Initialise the two phase-specific propagator stacks
    dim=spin_system.bas.offsets(end);
    prefix{n}=repmat(eye(dim),1,1,train_ticks+1,2);

    % Construct cumulative pulse propagators for the longest allowed train
    for k=1:train_ticks

        % Average drift at the interval endpoints, wrapping at one rotor turn
        left=1+mod(k-1,rotor_ticks);
        right=1+mod(k,rotor_ticks);
        midpoint=(drift(:,:,left)+drift(:,:,right))/2;

        % Advance the propagators for both RF phases over the same interval
        prefix{n}(:,:,k+1,1)=propagator(spin_system,midpoint+rf,dwell)*...
                             prefix{n}(:,:,k,1);
        prefix{n}(:,:,k+1,2)=propagator(spin_system,midpoint-rf,dwell)*...
                             prefix{n}(:,:,k,2);

    end

end

% Use matched phase conventions for the input and signed CT measurement
rho=sparse(5,2,1,dim,dim);
coil=coil_state(spin_system,'CT-',1);

% Signed Zeeman coefficient in Hz
nu_hz=spin_system.inter.basefrqs(1)/(2*pi);

% Report the quadrupolar shift
fprintf('CT second-order isotropic correction: %.4f Hz\n',...
        quad_iso_shift(nuc_spin,cq_hz(1),eta,nu_hz,0.5,-0.5));

% Label the transfer results
fprintf('Objective      Pulses  Duration/us   Train signed   Hold-out signed\n');
objectives={'Signed','Rate'};

% Optimise one pulse, then append the opposite phase and retune all durations
for j=1:numel(objectives)

    % Start each objective from the same single-pulse duration
    seed=seed_tick*ones(1,pulse_count);

    % Optimise pulse durations for each pulse count
    for n=1:pulse_count

        % Seed the durations for this train length
        ticks=seed(1:n);
        previous=[];

        % Cycle over discrete one-pulse changes until none improves the score
        while ~isequal(previous,ticks)

            % Save the durations before the sweep
            previous=ticks;

            % Sweep the candidate durations one pulse at a time
            for k=1:n

                % Current train and score before varying this pulse
                trial=ticks;
                best=conversion(ticks,prefix(1:2),rho,coil,objectives{j});

                % Pick the best duration for this pulse without moving on ties
                for candidate=pulse_ticks

                    % Score this duration with the other pulses fixed
                    trial(k)=candidate;
                    score=conversion(trial,prefix(1:2),rho,coil,objectives{j});

                    % Keep strictly improving changes
                    if score>best
                        ticks(k)=candidate;
                        best=score;
                    end

                end

            end

        end

        % Signed transfer on the design and hold-out sets
        [~,train]=conversion(ticks,prefix(1:2),rho,coil,'Signed');
        [~,held_out]=conversion(ticks,prefix(3:4),rho,coil,'Signed');

        % Report the signed transfer independently of either design objective
        fprintf('%-12s %6d %12.3f %14.6f %17.6f\n',...
                objectives{j},n,1e6*dwell*sum(ticks),train,held_out);

        % Use the last pulse duration as the seed for the appended pulse
        seed=[ticks repmat(ticks(end),1,pulse_count-n)];

    end

end

end

% Evaluate signed transfer and the selected optimisation objective
function [score,signal]=conversion(ticks,prefix,rho,coil,objective_name)

% Indices of the finite pulse boundaries
limits=[0 cumsum(ticks)]+1;

% Allocate one overlap per ensemble member
values=zeros(size(prefix));

% Propagate one matrix unit through the alternating pulse train
for n=1:numel(prefix)

    % Start the propagator at the identity
    P=eye(size(rho,1));

    % Recover and compose propagators in time order from matching phase prefixes
    for k=1:numel(ticks)
        phase=1+mod(k-1,2);
        P=prefix{n}(:,:,limits(k+1),phase)*prefix{n}(:,:,limits(k),phase)'*P;
    end

    % Measure the complex central-transition overlap
    values(n)=hdot(coil,P*rho*P');

end

% Signed transfer from the ensemble mean overlap
overlap=mean(values);
signal=real(overlap);

% Choose signed transfer or squared overlap modulus per squared tick count
if strcmp(objective_name,'Signed')
    score=signal;
else
    score=abs(overlap/sum(ticks))^2;
end

end


