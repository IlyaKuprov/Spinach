% Optimal control of H-alpha to carbonyl magnetisation transfer
% in a six-spin peptide fragment. The optimisation covers a range
% of RF powers and transmitter offsets.
%
% H-alpha shift: BMRB filtered glutamine mean, rounded to 4.26 ppm.
% Two-bond couplings: representative signed medians from BMRB
% entries 16581-16584 (https://doi.org/10.1002/prot.22672).
%
% The dynamics includes dissipative terms in the drift generator:
% C(O) and both nitrogens have rapid transverse relaxation. Four-
% spin correlation approximation is used, wherein five-spin and 
% higher correlations are dropped from the basis set.
%
% The waveform is optimised with LBFGS-GRAPE algorithm with point-
% by-point variation and a penalty on the waveform amplitude.
%
%          http://dx.doi.org/10.1016/j.jmr.2011.07.023
%
% Calculation time: hours.
%
% ilya.kuprov@weizmann.ac.il
% david.goodwin@inano.au.dk

function features_diss_drift()

% Magnetic field
sys.magnet=9.4;

% Spin system
sys.isotopes={'15N','1H','13C','13C','13C','15N'};
sys.labels={'N$_{(n)}$','HA','CA','CB','C','N$_{(n+1)}$'};

% Textbook chemical shifts, ppm
inter.zeeman.scalar={119.79, 4.26, 57.32, 27.71, 177.25, 115.55};

% One- and two-bond scalar couplings, Hz
inter.coupling.scalar=cell(6);
inter.coupling.scalar{1,2}=0.71;
inter.coupling.scalar{1,3}=-11;
inter.coupling.scalar{1,4}=-0.35;
inter.coupling.scalar{1,5}=-0.06;
inter.coupling.scalar{2,3}=140;
inter.coupling.scalar{2,4}=-4.6;
inter.coupling.scalar{2,5}=-4.5;
inter.coupling.scalar{3,4}=35;
inter.coupling.scalar{3,5}=55;
inter.coupling.scalar{3,6}=-8.2;
inter.coupling.scalar{4,5}=-0.41;
inter.coupling.scalar{5,6}=-15;

% Relaxation theory
inter.relaxation={'t1_t2'};
inter.r1_rates={ 1.0 1.0 1.0 1.0   1.0  1.0};
inter.r2_rates={50.0 1.0 1.0 1.0 100.0 50.0};
inter.equilibrium='zero';
inter.rlx_keep='diagonal';

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'IK-0'};
bas.inter_level={4};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Set up and normalise the initial state
rho_init=state(spin_system,{'Lz'},{2});
rho_init=rho_init/norm(full(rho_init),2);

% Set up and normalise the target state
rho_targ=state(spin_system,{'Lz'},{5});
rho_targ=rho_targ/norm(full(rho_targ),2);

% Control operators
LxH=operator(spin_system,'Lx','1H');
LxC=operator(spin_system,'Lx','13C');
LxN=operator(spin_system,'Lx','15N');
LyH=operator(spin_system,'Ly','1H');
LyC=operator(spin_system,'Ly','13C');
LyN=operator(spin_system,'Ly','15N');

% Offset operators
LzH=operator(spin_system,'Lz','1H');
LzC=operator(spin_system,'Lz','13C');
LzN=operator(spin_system,'Lz','15N');

% Dissipative drift Liouvillian
spin_system=assume(spin_system,'nmr');
L=hamiltonian(spin_system)+1i*relaxation(spin_system);

% Centre the proton transmitter on HA and set the other carriers in Hz
parameters.spins={'1H','13C','15N'};
parameters.offset=[ppm2hz(inter.zeeman.scalar{2},sys.magnet,'1H') 10000 -4800];
L=frqoffset(spin_system,L,parameters);

% Define control parameters
control.isotopes={'1H','13C','15N'};              % Isotopes
control.channels=[1; 1; 2; 2; 3; 3];              % Channel map
control.drifts={{L}};                             % Drift generator
control.operators={LxH,LyH,LxC,LyC,LxN,LyN};      % Control operators
control.off_ops={LzH,LzC,LzN};                    % Offset operators 
control.offsets={linspace(-100,100,3),...
                 linspace(-100,100,3),...
                 linspace(-100,100,3)};           % Offset ranges, Hz
control.rho_init={rho_init};                      % Starting state
control.rho_targ={rho_targ};                      % Destination state
control.pwr_levels=2*pi*linspace(0.9e3,1.1e3,5);  % Pulse power, rad/s
control.pulse_dt=4e-5*ones(1,500);                % Slice durations
control.penalties={'NS'};                         % Penalties
control.p_weights=0.01;                           % Penalty weights
control.method='lbfgs';                           % Optimisation method
control.max_iter=500;                             % Iteration limit

% Control trajectory analysis plots
control.plotting={'correlation_order','local_each_spin',...
                  'amp_controls','spectrogram'};

% Spinach housekeeping
spin_system=optimcon(spin_system,control);

% Seed the proton and carbon y controls at opposite ends of the pulse
guess=randn(6,500)/10; 
guess(2,1:20)=0.25;
guess(4,(end-20):end)=0.25;

% Run the optimisation
pulse=fmaxnewton(spin_system,@grape_xy,guess);

% Apply power level scaling
pulse=mean(control.pwr_levels)*pulse;
pulse=mat2cell(pulse,[1 1 1 1 1 1]);

% Run a test simulation using the optimal pulse
report(spin_system,'running test simulation...');
rho=shaped_pulse_xy(spin_system,L,control.operators,pulse,...
                    control.pulse_dt,rho_init,'expv-pwc');
fidelity=real(rho_targ'*rho);
report(spin_system,['Re[<target|rho(T)>] = ' num2str(fidelity)]);

end

