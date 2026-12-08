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
rf_ref_hz=10e3;
control.amplitudes=seed(:,1).'/rf_ref_hz;
phase=deg2rad(seed(:,2).');

% Pulse slice durations and RF power level
control.pulse_dt=0.5e-6*ones(size(phase));
control.pwr_levels=2*pi*rf_ref_hz;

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
cart_ops={Lx,Ly,Lz};

% Squared Frobenius norms for the Cartesian projections
op_norm_sq=zeros(size(cart_ops));
for j=1:numel(cart_ops)
    op_norm_sq(j)=real(hdot(cart_ops{j},cart_ops{j}));
end

% Scale roundoff from two products and a Frobenius dot by the rotation norm
rot_tol=(2*size(Lx,1)+numel(Lx))*eps*sqrt(numel(cart_ops));

% Build the drift and target for each offset
for n=1:numel(offsets)

    % Drift Hamiltonian for this offset
    control.drifts{n}={2*pi*offsets(n)*Lz};

    % Quarter turn about the dispersed transverse axis
    rot_axis=[cos(dispersion(n));sin(dispersion(n));0];
    target=expm(-1i*(pi/2)*(rot_axis(1)*Lx+rot_axis(2)*Ly));

    % Preallocate the Cartesian rotation matrix
    rotation=zeros(3);

    % Project each rotated spin operator onto the Cartesian basis
    for k=1:3
        rotated_op=target*cart_ops{k}*target';
        for j=1:3
            rotation(j,k)=real(hdot(cart_ops{j},rotated_op))/op_norm_sq(j);
        end
    end

    % Check the complete target rotation against Rodrigues' quarter-turn formula
    cross_axis=[ 0           -rot_axis(3)  rot_axis(2);...
                 rot_axis(3)  0           -rot_axis(1);...
                -rot_axis(2)  rot_axis(1)  0];
    assert(norm(rotation-rot_axis*rot_axis'-cross_axis,'fro')<rot_tol);

    % Store the target gate for this offset
    control.gate_targets{n}=target;

end

% Check that the dispersion is even in the offset
assert(isequal(dispersion,fliplr(dispersion)));

% Optimal control housekeeping
spin_system=optimcon(spin_system,control);

% Score the unchanged seed
[~,seed_fidelity]=grape_phase(phase,spin_system);

% Refine its phases at fixed amplitudes
phase=fmaxnewton(spin_system,@grape_phase,phase);

% Score the refined pulse
[~,refined_fidelity]=grape_phase(phase,spin_system);

% Compare the seed and refined gate fidelities
fprintf('SORDOR seed and refined gate fidelity: %.10g %.10g\n',...
        seed_fidelity(1),refined_fidelity(1));

end


