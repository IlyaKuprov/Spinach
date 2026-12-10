% Powder-averaged stimulated-echo ESEEM on a model electron-proton
% pair, comparing ideal and 25 ns rectangular 90-degree pulses after
% transverse preparation, following Fig. 2C of Goodwin et al.,
% https://doi.org/10.1016/j.jmro.2026.100218. The experiment uses
% the same timing and interaction parameters, but with Spinach's
% spherical quadrature and a 256-point storage trace. The electron
% offset distribution is uniform over 30 MHz, with an Lx receiver.
%
% Calculation time: about one minute with four local workers
%
% Talos <talos@spindynamics.org>

function eseem_3p_powder()

% Set the proton Larmor frequency
sys.isotopes={'E','1H'};
sys.magnet=2*pi*14.8e6/spin('1H');

% Tilted axial hyperfine tensor
hf_axis=[1; 0; 1]/sqrt(2);
inter.coupling.matrix={[],1e6*(3*(hf_axis*hf_axis')-eye(3)); [],[]};

% Use the complete two-spin basis
bas.formalism='zeeman-liouv';
bas.approximation={'none'};

% Parallel execution and reporting
sys.parallel={'processes',4};
sys.output='hush';

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Specify preparation, receiver, and pulse operator
parameters.spins={'E'};
parameters.rho0=state(spin_system,'Lx','E');
parameters.coil=coil_state(spin_system,'Lx','E');
parameters.pulse_op=operator(spin_system,'Lx','E');

% Sequence timing
parameters.tau=104e-9;
parameters.timestep=4e-9;
parameters.npoints=256;

% Powder averaging grid
parameters.grid='rep_2ang_100pts_sph';

% Uniform electron offset distribution and pulse durations
offsets=-15e6:0.5e6:15e6;
durations=[0 25e-9];

% Initialise the sums of complex echoes over electron offsets
fid=zeros(parameters.npoints,numel(durations));

% Simulate both pulse durations
for n=1:numel(durations)

    % Keep the flip angle fixed while changing the pulse duration
    parameters.pulse_duration=durations(n);

    % Integrate over static orientations at each electron offset
    for k=1:numel(offsets)
        parameters.offset=offsets(k);
        fid(:,n)=fid(:,n)+powder(spin_system,@eseem_3p,parameters,'esr');
    end

end

% Average the echoes over the electron offsets
fid=fid/numel(offsets);

% Storage-delay axis in microseconds
time_axis=(0:(parameters.npoints-1))*parameters.timestep*1e6;

% Plot the in-phase quadrature against storage delay
kfigure();
plot(time_axis,real(fid));
kxlabel('storage delay, $\mu$s');
kylabel('in-phase echo amplitude');
klegend({'Hard pulses','25 ns pulses'});
kgrid;

end


