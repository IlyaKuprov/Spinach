% HADES optimisation of a four-slice proton excitation pulse that takes
% longitudinal magnetisation to positive X in the presence of RF power
% miscalibration and resonance offset. HADES (Lindale, Sarkar, and Reif,
% arXiv:2612.01801v1) trains on all three offsets at one randomly chosen
% RF power level per batch. The four corners of the offset and RF power
% grid make the fixed convergence monitor; the fidelity reported at the
% end uses all nine ensemble members.
%
% The stopping test uses gains in the best monitor score, whereas the
% returned pulse is the current accepted solution; the console reports
% both at every check.
%
% Calculation time: 8 minutes on one worker.
%
% talos@spindynamics.org

function features_hades()

% Magnetic field
sys.magnet=14.1;

% Spin system
sys.isotopes={'1H'};

% Chemical shifts, ppm
inter.zeeman.scalar={0.0};

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% One worker is sufficient for nine ensemble members
sys.parallel={'processes',1};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Get the control operators
Lx=operator(spin_system,'Lx','1H');
Ly=operator(spin_system,'Ly','1H');
Lz=operator(spin_system,'Lz','1H');

% Set up and normalise the initial and the target state
rho_init=Lz/norm(Lz,'fro');
rho_targ=Lx/norm(Lx,'fro');

% Get the drift Hamiltonian
D=hamiltonian(assume(spin_system,'nmr'));

% Define control parameters
control.isotopes={'1H'};                         % Isotopes
control.channels=[1 1];                          % Channel map
control.drifts={{D}};                            % Drift operator
control.operators={Lx,Ly};                       % Control operators
control.rho_init={rho_init};                     % Starting state
control.rho_targ={rho_targ};                     % Target state
control.off_ops={Lz};                            % Offset operator
control.offsets={[-250 0 250]};                  % Offset distribution, Hz
control.pwr_levels=2*pi*1000*[0.9 1.0 1.1];      % Power levels, per channel
control.pulse_dt=125e-6*ones(1,4);               % Pulse interval grid
control.penalties={'none'};                      % Penalty types
control.p_weights=0;                             % Penalty weights
control.method='hades';                          % Optimisation method
control.max_iter=1200;                           % Termination condition
control.hades_length=2;                          % Iterations per batch
control.hades_sigma=0.04;                        % Probe displacement
control.hades_step=0.02;                         % Initial step length

% Ensemble weights: the centre of each distribution counts twice
mass=[1; 2; 1];
control.ens_weights=@(c)mass(c(:,3)).*mass(c(:,4));

% Training batches: all offsets at one power level
control.hades_groups=@(c)c(:,3);

% Convergence monitor: four corners of the power and offset grid
control.hades_check=@(c)(c(:,3)~=2)&(c(:,4)~=2);

% Plotting options
control.plotting={'xy_controls'};

% Spinach housekeeping
spin_system=optimcon(spin_system,control);

% Initial guess
guess=[zeros(1,4); 0.25*ones(1,4)];

% Reproducible batch and probe sequence
rng(7,'twister');

% HADES optimisation
pulse=fmaxnewton(spin_system,@grape_xy,guess);

% Fidelity on the complete ensemble
[~,fidelity]=ensemble(pulse,spin_system);

% Report the result
report(spin_system,['full ensemble fidelity: ' num2str(fidelity,'%.6f')]);

end

