% Compares the periodic Hilbert-space MAS FID of one tilted
% crystallite with direct propagation on successively finer rotor
% grids. The acquisition dwell remains one third of a rotor period.
%
% talos@spindynamics.org

function periodic_mas_trace()

% Magnet field and isotope for one carbon
sys.magnet=9.4;
sys.isotopes={'13C'};

% Parallel pool
sys.parallel={'processes',1};

% Non-axial chemical shift tensor
inter.zeeman.eigs={[-42 -14 62]};
inter.zeeman.euler={[0.3 0.7 -0.5]};

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Rotor rate and axis
parameters.rate=6000;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];

% Offset and rotating frames
parameters.spins=spin_system.comp.isotopes;
parameters.offset=0;
parameters.rframes={};

% Crystallite orientation and MAS frame
parameters.grid='single_crystal';
parameters.orientation=[0 0 0];
parameters.masframe='rotor';

% RF and acquisition settings
parameters.tick_rf={};
parameters.start_tick=1;
parameters.dwell=1/(3*parameters.rate);
parameters.npoints=13;

% Initial state and receiver
parameters.rho0=state(spin_system,'Lx','13C');
parameters.coil=coil_state(spin_system,'L+','13C');

% Keep the acquisition grid fixed while refining the rotor left endpoints
ranks=[4 13 40 121];

% Preallocate one complex FID per rotor grid
traces=complex(zeros(numel(ranks),parameters.npoints));

% Compare periodic acquisition with direct propagation
for n=1:numel(ranks)

    % Acquire with the periodic callback
    parameters.max_rank=ranks(n);
    traces(n,:)=singlerot(spin_system,@periodic_acquire,parameters,'nmr');

    % Build the reference rotor stack
    drift=rotor_stack(spin_system,parameters,'nmr');

    % Tick duration and number of ticks per acquisition dwell
    tick_time=1/(parameters.rate*numel(drift));
    sample_stride=numel(drift)/3;
    tick_count=sample_stride*(parameters.npoints-1);

    % Initialise the reference FID at time zero
    rho=parameters.rho0;
    ref=complex(zeros(1,parameters.npoints));
    ref(1)=trace(parameters.coil'*rho);

    % Evolve each physical tick and sample only at acquisition dwells
    for k=1:tick_count

        % Step toward decreasing rotor phase
        rho=step(spin_system,drift{mod(1-k,numel(drift))+1},rho,tick_time);

        % Record the complex receiver projection on the acquisition grid
        if mod(k,sample_stride)==0
            ref(1+k/sample_stride)=trace(parameters.coil'*rho);
        end

    end

    % Both routes accumulate two-sided product roundoff across the ticks
    roundoff=4*size(rho,1)*tick_count*eps;

    % Rotor-stack rounding shifts the diagonal energy gap by at most one bin
    phase_tol=tick_count*tick_time*spin_system.tols.liouv_zero;

    % Compare complex FIDs on this rotor grid
    assert(norm(traces(n,:)-ref)<=(roundoff+phase_tol)*norm(ref));

end

% Verify convergence separately from the equal-grid route comparison
errors=vecnorm(diff(traces,1,1),2,2);
assert(all(diff(errors)<0));

% Report the change in complex FID after each refinement
disp(errors);

% Acquisition times in milliseconds
time=1e3*parameters.dwell*(0:parameters.npoints-1);

% Plot the complex trace at the finest rotor resolution
kfigure();
plot(time,real(traces(end,:)),time,imag(traces(end,:)));
kxlabel('Acquisition time, ms');
kylabel('Receiver amplitude'); kgrid;
klegend({'Real','Imaginary'});

end


