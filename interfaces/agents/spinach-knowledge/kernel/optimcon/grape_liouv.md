# kernel/optimcon/grape_liouv.m

- Signature: `[traj_data,fidelity,grad,hess]=grape_liouv(spin_system,drifts,controls,waveform,rho_init,rho_targ,fidelity_type)`
- Source: [kernel/optimcon/grape_liouv.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/optimcon/grape_liouv.m)

## Purpose

Evaluates the GRAPE objective and its first derivatives for one shaped pulse, propagating an initial state and projecting onto a target state. This is a low-level contribution routine, not the optimiser; its source directs callers to wrappers such as `grape_xy.m` and `grape_phase.m`.

## Inputs and array shapes

- `spin_system` is the Spinach system set up for optimal control. This routine reads settings from `spin_system.control`; it does not establish their defaults.
- `drifts` is a cell array of square drift generators. One matrix represents a time-independent drift; multiple matrices represent time-dependent drifts. `controls` is a cell array of control generators in the selected formalism.
- `waveform` is a real numeric array with one row per control and `spin_system.control.pulse_ntpts` columns; entries are control amplitudes in rad/s. For the rectangle integrator, each column is a piecewise-constant interval. For the trapezium integrator, the columns are pulse nodes and `pulse_dt` has one fewer element than the waveform columns.
- `rho_init` and `rho_targ` are numeric column vectors in the chosen state-vector formalism. The initial state is not used for stroboscopic steady-state optimisation.
- `fidelity_type` selects the real part, imaginary part, or absolute square of the state overlap: `'real'`, `'imag'`, or `'square'`. The internal `'complex'` mode returns the raw terminal overlap and its complex derivative for coherent gamma-group reduction. The supported state-vector formalisms are `sphten-liouv`, `zeeman-liouv`, and `zeeman-wavef`.

The control setting `fid_type` is separate: it must be `'terminal'` or `'average'`. Terminal mode uses the final pulse node; average mode averages the fidelity over nodes 1 through N. The source does not assign a default for either setting.

## Derivatives, masks, and limits

The returned `grad` differentiates the fidelity with respect to the waveform amplitudes. If `spin_system.control.freeze` is empty, the routine substitutes an all-false mask the size of `waveform`; otherwise it indexes the supplied mask by control row and time column. Frozen entries receive zero gradient. When a Hessian is requested, frozen rows and columns are zeroed and their diagonal entries are set to one.

The fourth output `hess` is not available with the piecewise-linear `'trapezium'` integrator, stroboscopic steady states, nonempty keyhole schedules, average-fidelity mode, or trajectory penalties. In the supported state-vector formalisms, keyholes are also rejected for `'newton'` and `'goodwin'` methods; first-order `'lbfgs'` and `'rbfgs'` methods allow keyholes outside steady-state mode. Empty schedules remain available. The steady-state adjoint dresses the target using the unprojected cycle; a keyhole need not commute with that dressing. These are source guards, not a list of all optimiser methods.

In stroboscopic `sphten-liouv` optimisation, every substance unit coordinate `bas.offsets(n)+1` must vanish in the target observable. Destination dressing solves the adjoint fixed-point system only on the remaining coordinates and reinserts zero unit components, removing all conserved trace directions rather than just the first.

## Second derivatives within a time slice

For controls `k` and `j` in the same slice, the routine propagates the three-block auxiliary generator `[L C_k 0; 0 L C_j; 0 0 L]` with `step` and stores twice the top block of the result. That block is one ordered term of the second directional derivative of the slice exponential; the complete mixed derivative is the sum of the two orderings (Higham and Relton, <https://doi.org/10.1137/130945259>). For `k==j` the two orderings coincide, so twice one block is already the full second derivative. For `k~=j` the sum is formed in the final symmetrisation, where Hessian blocks belonging to one slice are replaced by `(hess+hess.')/2`.

Blocks coupling different slices are computed for one triangle only and are filled by `hess+hess.'` without the division. The factor of two and the slice-dependent symmetrisation therefore belong together: changing either alone gives a wrong Hessian. To test the ordering, choose two controls whose ordered blocks differ and compare the mixed derivative with finite differences of the fidelity. Symmetry alone cannot detect incorrect averaging. Even commuting controls can give different ordered blocks if the slice generator does not commute with them.

## Additional control transformations

A nonzero `dead_time` pulls the target backward through the last drift. A nonempty `prefix` transforms the initial state using the first drift, and a nonempty `suffix` transforms the target using the last drift. With the Bloch-Siegert option enabled, the per-control response operator contributes an amplitude-squared term to the slice generator, with its corresponding amplitude derivative.

The routine sums the operators in `traj_pen`, averages their expectation values over the same nodes used by the average-fidelity calculation, and subtracts this cost and its gradient. Trajectory penalties are rejected for stroboscopic steady states and whenever `phase_cycle` is nonempty. This function contains no phase-cycle mask or wrapper transformation; those are outside this mapped source. The forward trajectory, when returned, is a stack of state vectors across the pulse nodes. Zero fidelities and derivatives are accepted for auxiliary costates; initial-guess checks belong to the assembled objective rather than this contribution.

[Spinach Wiki page](https://spindynamics.org/wiki/index.php?title=grape_liouv.m)
