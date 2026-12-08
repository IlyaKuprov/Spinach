% One-spin state transfer with circular peak RF and a pulse energy cap.
% A frozen sample is included in both feasibility checks and energy.
%
% talos@spindynamics.org

function peak_rms_design()

% One proton at zero field
sys.magnet=0;
sys.isotopes={'1H'};

% Parallel and output options
sys.parallel={'processes',1};
sys.output='hush';

% Chemical shift
inter.zeeman.scalar={0};

% Full Hilbert-space basis
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Spin operators for the longitudinal-to-transverse transfer
Lx=operator(spin_system,'Lx','1H');
Ly=operator(spin_system,'Ly','1H');
Lz=operator(spin_system,'Lz','1H');

% Two transverse RF quadratures and a drift-free transfer
control.isotopes={'1H'};
control.channels=[1 1];
control.operators={Lx,Ly};
control.rho_init={Lz};
control.rho_targ={Lx};
control.drifts={{sparse(2,2)}};

% Pulse timing, power, and optimiser settings
control.pwr_levels=1;
control.pulse_dt=[0.05 0.15];
control.method='lbfgs';
control.penalties={'none'};
control.p_weights=0;
control.plotting={};

% Spinach housekeeping
spin_system=optimcon(spin_system,control);

% Freeze the first sample at zero and allow peak RF in the second
peak=2;
fixed=[0;0];
energy=control.pulse_dt(2)*peak^2;

% Scale the SQP step tolerance to the peak RF amplitude
options=optimoptions('fmincon','Display','off','Algorithm','sqp');
rf_tol=peak*options.StepTolerance;

% Solve the bounded design and check the known resonant optimum
[free,fidelity]=fit_pulse(spin_system,peak,energy,fixed,options);
assert(norm(free-[0;peak])<rf_tol);

% Report the peak RF, pulse energy, and fidelity
disp(['Peak ' num2str(norm(free),'%.6f') ' rad/s, energy '...
      num2str(control.pulse_dt(2)*sum(free.^2),'%.6f') ' rad^2/s, fidelity '...
      num2str(fidelity,'%.6f')]);

% Check an energy-limited solution starting from zero RF
[free,~]=fit_pulse(spin_system,peak,energy/4,fixed,options);
assert(norm(free-[0;peak/2])<rf_tol);

% Refuse a frozen waveform that already exceeds the energy budget
try
    fit_pulse(spin_system,peak,energy/8,[0;peak],options);
    refused=false;
catch err
    refused=strcmp(err.identifier,'Spinach:peak_rms:infeasible');
end
assert(refused);

end

% Solve the constrained two-quadrature design without clipping trial points
function [free,fidelity]=fit_pulse(spin_system,peak,energy,fixed,options)

% Deduct the frozen sample energy before optimising the free quadratures
dt=spin_system.control.pulse_dt;
remaining=energy-dt(1)*sum(fixed.^2);

% Check the frozen sample against both limits
if norm(fixed)>peak||remaining<0
    error('Spinach:peak_rms:infeasible',...
          'frozen RF violates the peak or energy limit.');
end

% Set up SQP with the physical objective and explicit nonlinear constraints
objective=@(free)physical_cost(free,fixed,spin_system);
constraint=@(free)limits(free,peak,remaining,dt(2));

% Optimise the free quadratures from a feasible zero start
[free,cost,exitflag]=fmincon(objective,zeros(2,1),[],[],[],[],[],[],...
                             constraint,options);

% Check convergence and feasibility
assert(exitflag>0&&all(limits(free,peak,remaining,dt(2))<=...
                       options.ConstraintTolerance));

% Recover the physical fidelity
fidelity=-cost;

end

% Evaluate the negative physical GRAPE fidelity
function cost=physical_cost(free,fixed,spin_system)

% Negate the fidelity without the penalty terms
[~,fidelity]=grape_xy([fixed free],spin_system);
cost=-fidelity(1);

end

% Return the circular peak and energy constraint residuals
function [ineq,eq]=limits(free,peak,remaining,dt)

% Bound the squared RF norm and the energy of the free sample
norm_sq=sum(free.^2);
ineq=[norm_sq-peak^2; dt*norm_sq-remaining];
eq=[];

end


