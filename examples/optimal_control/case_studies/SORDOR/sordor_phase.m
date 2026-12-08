% Phase-only SORDOR design at a fixed quadratic dispersion setting.
% Scores the unmodified BURBOP seed before a short optimisation. This is
% a reduced offset grid and not the published dispersion-parameter sweep.
% Source: https://doi.org/10.1016/j.jmro.2026.100218
%
% Talos <talos@spindynamics.org>

function sordor_phase()

% Single proton in a static magnetic field
sys.isotopes={'1H'};
sys.magnet=1;

% Parallel pool and reporting
sys.parallel={'processes',2};
sys.output='hush';

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,struct());
spin_system=basis(spin_system,bas);

% Construct the Cartesian spin operators used in the control and target
Lx=operator(spin_system,'Lx','1H');
Ly=operator(spin_system,'Ly','1H');
Lz=operator(spin_system,'Lz','1H');

% Read the source waveform without changing its amplitudes or phases
seed=readmatrix(fullfile(fileparts(mfilename('fullpath')),'burbop_seed.txt'));

% Seed amplitudes relative to 10 kHz and phases in radians
control.amplitudes=seed(:,1).'/1e4;
phase=deg2rad(seed(:,2).');

% Pulse slice durations and RF power level
control.pulse_dt=0.5e-6*ones(size(phase));
control.pwr_levels=2*pi*1e4;

% Two transverse control axes on the proton channel
control.isotopes={'1H'};
control.channels=[1;1];
control.operators={Lx,Ly};

% Short phase optimisation without penalties
control.method='lbfgs';
control.max_iter=2;
control.penalties={'none'};
control.p_weights=0;

% Quadratic dispersion of the quarter-turn axis across the offset grid
offsets=linspace(-20e3,20e3,9);
dispersion=pi*(sum(control.pulse_dt)/25e-6)*0.25*(1-(offsets/40e3).^2);

% Pair each drift with its frequency-dependent target
control.ens_corrs={'rho_drift'};
control.drifts=cell(size(offsets));
control.gate_targets=cell(size(offsets));

% Cartesian spin operators for checking the target rotations
controls={Lx,Ly,Lz};

% Build the drift and target for each offset
for n=1:numel(offsets)

    % Drift Hamiltonian for this offset
    control.drifts{n}={2*pi*offsets(n)*Lz};

    % Quarter turn about the dispersed transverse axis
    axis=[cos(dispersion(n));sin(dispersion(n));0];
    target=expm(-1i*(pi/2)*(axis(1)*Lx+axis(2)*Ly));

    % Preallocate the Cartesian rotation matrix
    rotation=zeros(3);

    % Project each rotated spin operator onto the Cartesian basis
    for k=1:3
        for j=1:3
            rotation(j,k)=real(hdot(controls{j},target*controls{k}*target'))/...
                          real(hdot(controls{j},controls{j}));
        end
    end

    % Check the complete target rotation against Rodrigues' quarter-turn formula
    cross_axis=[ 0       -axis(3)  axis(2);...
                 axis(3)  0       -axis(1);...
                -axis(2)  axis(1)  0];
    assert(norm(rotation-axis*axis'-cross_axis,'fro')<1e-12);

    % Store the target gate for this offset
    control.gate_targets{n}=target;

end

% Check that the dispersion is even in the offset
assert(isequal(dispersion,fliplr(dispersion)));

% Optimal control housekeeping
spin_system=optimcon(spin_system,control);

% Score the unchanged seed
[~,before]=grape_phase(phase,spin_system);

% Refine its phases at fixed amplitudes
phase=fmaxnewton(spin_system,@grape_phase,phase);

% Score the refined pulse
[~,after]=grape_phase(phase,spin_system);

% Compare the seed and refined gate fidelities
fprintf('SORDOR seed and refined gate fidelity: %.10g %.10g\n',...
        before(1),after(1));

end


