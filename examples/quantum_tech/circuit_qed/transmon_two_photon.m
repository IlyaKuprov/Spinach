% GRAPE transfer from |0> to |2> in a four-level Duffing transmon.
% The carrier lies halfway between the 0-1 and 1-2 transitions, at
% two-photon resonance. The intended pathway involves a virtual |1>
% state, but the final |2> population does not establish the pathway.
% Model and parameters from Example 2 of the GRAPE_SCQ package.
%
% Calculation time: minutes
%
% ilya.kuprov@weizmann.ac.il

function transmon_two_photon()

% Magnet field
sys.magnet=0;

% Particle specification
sys.isotopes={'T4'};

% Transmon detuning from the carrier and anharmonicity
inter.modes.frqs={100e6};
inter.modes.anharms={-200e6};

% Formalism and basis
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Drift Hamiltonian from the declared interactions
H=hamiltonian(assume(spin_system,'cavity'));

% Quadrature control operators of the transmon mode
Cr=operator(spin_system,'C',1); An=operator(spin_system,'A',1);
Cx=(Cr+An)/2; Cy=1i*(Cr-An)/2;

% Build source and destination states
rho_init=state(spin_system,'BL1',1);
rho_targ=state(spin_system,'BL3',1);
rho_init=rho_init/norm(rho_init,'fro');
rho_targ=rho_targ/norm(rho_targ,'fro');

% Define control parameters
control.isotopes={'T4'};
control.channels=[1;1];
control.drifts={{H}};
control.operators={Cx,Cy};
control.rho_init={rho_init};
control.rho_targ={rho_targ};
control.pwr_levels=2*pi*100e6;
control.pulse_dt=1e-10*ones(1,200);
control.penalties={'NS'};
control.p_weights=0.001;
control.method='lbfgs';
control.max_iter=200;

% Plots during optimisation
control.plotting={'xy_controls'};

% Spinach housekeeping
spin_system=optimcon(spin_system,control);

% Smooth deterministic initial guess
guess=[0.1*sin(pi*(1:200)/200); 0.3*cos(pi*(1:200)/200)];

% Run the optimisation, get normalised pulse
pulse=fmaxnewton(spin_system,@grape_xy,guess);

% Propagate the optimal pulse and record populations
dts=spin_system.control.pulse_dt; nslices=numel(dts);
rho=rho_init; pops=zeros(4,nslices+1); pops(:,1)=real(diag(rho));
for n=1:nslices

    % Construct the slice propagator
    slice_ham=H+spin_system.control.pwr_levels*(pulse(1,n)*Cx+pulse(2,n)*Cy);
    P=propagator(spin_system,slice_ham,dts(n));

    % Advance the state and record the level populations
    rho=P*rho*P'; pops(:,n+1)=real(diag(rho));

end

% Check the final population of the second excited state
if pops(3,end)<0.99
    error('final population of the second excited state is below 0.99.');
end

% Plot the level populations under the optimal pulse
kfigure(); plot(1e9*[0 cumsum(dts)],pops','LineWidth',1.5);
axis tight; kgrid; kxlabel('time, ns');
kylabel('level populations');
ktitle('$|0\rangle$ to $|2\rangle$ transfer with the carrier midway between 0-1 and 1-2');
klegend({'$|0\rangle$','$|1\rangle$','$|2\rangle$','$|3\rangle$'},...
        'Location','Best');

end

