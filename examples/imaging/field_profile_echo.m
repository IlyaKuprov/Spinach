% Uniform-field phase and an analytic gradient echo in a 1D sample.
% Equal voxel weights give the discrete counterpart of a sinc echo.
%
% talos@spindynamics.org

function field_profile_echo()

% Specify one proton in the main magnetic field
sys.isotopes={'1H'};
sys.magnet=5.9;

% No chemical shift
inter.zeeman.scalar={0};

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Parallel pool and output settings
sys.parallel={'processes',1};
sys.output='hush';

% Spinach housekeeping
spin_system=basis(create(sys,inter),bas);

% Set a uniform 20 Hz resonance offset
parameters.spins=spin_system.comp.isotopes;
parameters.offset=20;

% Stationary sample without flow or diffusion
parameters.u=0;
parameters.diff=0;

% Spatial grid and differentiation scheme
parameters.dims=0.04;
parameters.npts=41;
parameters.deriv={'period',3};

% Timing of the gradient reversal
parameters.g_step_dur=1e-4;
parameters.g_n_steps=20;

% No relaxation
parameters.rlx_ph={};
parameters.rlx_op={};

% Initial and detection phantoms with equal voxel weights
parameters.rho0_ph={ones(parameters.npts,1)};
parameters.rho0_st={state(spin_system,'Lz','1H')};
parameters.coil_ph={ones(parameters.npts,1)/parameters.npts};
parameters.coil_st={coil_state(spin_system,'L+','1H')};

% Establish the uniform-field phase
parameters.g_amp=0;
uniform=imaging(spin_system,@grad_echo,parameters);

% Apply the linear field profile
parameters.g_amp=1e-4;
echo=imaging(spin_system,@grad_echo,parameters);

% Acquisition times relative to the echo centre
duration=parameters.g_n_steps*parameters.g_step_dur;
times=(-parameters.g_n_steps:parameters.g_n_steps).'*parameters.g_step_dur;

% Calculate the discrete analytic echo using the actual voxel centres
positions=((1:parameters.npts)-(parameters.npts+1)/2)*(parameters.dims/parameters.npts);
gamma=spin_system.inter.gammas(1);
profile=mean(exp(1i*gamma*parameters.g_amp*times*positions),2);

% Uniform-field phase relative to the first acquired point
phase=exp(-2i*pi*parameters.offset*(times+duration));

% Remove the uniform-field phase from the echo
echo=echo./uniform;

% Half a frequency grid cell and six real operations per complex phase step
step_tol=parameters.g_step_dur*spin_system.tols.liouv_zero/2+6*eps;

% Budget three gradient legs and the voxel sum in each unit-scale trace
trace_tol=3*parameters.g_n_steps*step_tol+parameters.npts*eps;

% Both sides of the ratio carry error, as does the reference voxel mean
ratio_tol=2*trace_tol/(1-trace_tol)+parameters.npts*eps;

% Check the uniform-field phase and gradient refocusing
assert(max(abs(uniform/uniform(1)-phase))<ratio_tol);
assert(max(abs(echo-profile))<ratio_tol);

% Plot the in-phase signal after removing the uniform-field phase
kfigure();
plot(times,real(echo),times,real(profile),'--');
kxlabel('time from echo centre, seconds');
kylabel('normalised in-phase signal');
klegend({'Spatial calculation','Analytic voxel sum'});

end

