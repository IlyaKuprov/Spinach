# kernel/optimcon/ensemble.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/optimcon/ensemble.m) · [Spinach Wiki](https://spindynamics.org/wiki/index.php?title=ensemble.m)

- Signature: `[traj_data,fidelity,gradient,hessian]=ensemble(waveform,spin_system)`

## Purpose and objective

Evaluates the GRAPE figure of merit for every selected case in the ensemble catalog, distributes cases across the workers, and reduces their outputs on the client. In ungrouped mode, each case is passed the configured `control.fidelity` method. The returned fidelity is the weighted mean of the raw per-case fidelities in catalog order; requested gradients and Hessians use the same weights and total mass. The gradient has the waveform shape and the Hessian is a square matrix with one row and column per waveform sample.

The cases are defined by the catalog built in `optimcon.m`: state-target pairs, drift generators, power levels, resonance-offset combinations, phase-cycle rows and distortion functions. Per-case transformations and the chain rule for distortions are handled by `ens_block.m`.

## Inputs and constraints

- `waveform`: real normalised control coefficients, multiplied by each case power in rad/s before distortion, with `ncontrols` rows. It has `pulse_nsteps` columns for the rectangle integrator and `pulse_nsteps + 1` for the trapezium integrator. The wrapper checks type and shape but does not explicitly test sample finiteness.
- `spin_system`: spin system whose ensemble problem has been prepared by `optimcon.m`. The live `control.ens_weights` must be a finite, nonnegative numeric column in catalog order, with finite positive total mass. Rows with zero weight are omitted before waveform distortion and propagation; active rows remain with their original workers. If `control.return_traj` is absent, the wrapper sets it to `false`.

Call on the same parallel pool that was open when `optimcon.m` ran. Inside a `parfor` body on a worker, where no pool is visible, `optimcon.m` must run in the same loop body; the ensemble cases are then evaluated serially on that worker. The function rejects a changed pool, modified frozen generators/operators, or a changed ensemble composition. A Hessian request requires the rectangle integrator and no waveform distortions.

At setup, workers receive the full catalogue, distortion table and sampling maps in their shared invariant data. On each subsequent objective call the live packet contains only active catalogue rows and their referenced distortions. A temporary row map changes neither the original catalogue nor the order of physical stages or reductions; changing a same-shaped distortion table after setup remains effective.

## Outputs

- `traj_data`: an `n_cases x 1` cell array of per-case trajectory structures in catalog order, with empty cells at inactive positions. If `'average'` is in `control.traj_opts`, returns a one-element cell containing a structure whose `forward` member is the weighted mean forward trajectory.
- `fidelity`: scalar mean figure of merit over catalog cases.
- `gradient`: mean fidelity derivative with respect to waveform samples, with the same dimensions as `waveform`, returned when requested.
- `hessian`: mean fidelity Hessian with dimensions `numel(waveform) x numel(waveform)`, returned when requested and supported.

For terminal squared overlap, `optimcon` accepts a row of positive integer drift labels in `control.gamma_groups`. Within each label, only cases that match on all non-drift catalogue coordinates interfere. Grouped objectives support first-derivative methods, not Hessians or trajectory penalties. Cooperative impurity gradients still use linear auxiliary overlaps. Individual squared overlaps are computed only for diagnostic plots; the group sums always use the complex amplitudes.

For gate control, fidelity is the weighted mean of the squared normalised trace overlaps, not the square of a mean trace. The trajectory structures carry no density trajectory; no gate Hessian is returned.

Normalised quadrature coefficients use the precision of the weight sum. This preserves single precision and permits integer multiplicities without integer division.
