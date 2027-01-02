# kernel/optimcon/wrappers/grape_coop.m

- Signature: `[traj_data,fidelity,gradient]=grape_coop(phi_profile,spin_system)`

Builds a cooperative two-pulse phase cycle for a point-to-point transformation. The executable code divides `phi_profile` into row blocks: the first `ncontrols/2` rows feed pulse A and the remaining rows feed pulse B. Each block is evaluated by `grape_phase`; `traj_data` returns the two trajectory outputs as a pair.

For each pulse, the wrapper removes the component of the final state parallel to the single target state. It sums the two residual impurities and subtracts the catalog-weighted mean squared norm of that sum from the first fidelity slice; Hilbert-space states use `hdot`, while other formalisms use an explicit orthogonal projector. The reported fidelity averages the two pulse fidelities. The gradient stacks their phase gradients, averages them, and subtracts the impurity-cancellation gradient from the first slice; other penalty slices remain separate.

The impurity is measured at the pulse end. Only the primary overlaps use the receiver phase, suffix, and dead time. The impurity derivatives retain the initial and transmitter phases but use the residuals directly as pulse-end targets.

A nonempty `control.freeze` mask has the same row-block layout as the combined phase profile. Each pulse applies its own mask to both primary-transfer and impurity-cancellation derivatives; freezing does not alter the objective or the other pulse's unfrozen derivatives. An empty mask leaves every phase free.

The guards require exactly one initial state, one nonzero target, an even control count, and reject HADES, nonuniform catalogue maps (use `drift_weights` for drift quadrature), average-fidelity mode, and trajectory penalties. The function is phase-modulated and does not run an optimiser or select a line-search method.

[Source](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/optimcon/wrappers/grape_coop.m) · [Wiki](https://spindynamics.org/wiki/index.php?title=grape_coop.m)
