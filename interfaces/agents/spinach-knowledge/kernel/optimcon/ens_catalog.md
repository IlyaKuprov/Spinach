# kernel/optimcon/ens_catalog.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/optimcon/ens_catalog.m) · [Spinach Wiki](https://spindynamics.org/wiki/index.php?title=ens_catalog.m)

- Signature: `[catalog,ens_sizes,case_weights]=ens_catalog(control)`

## Purpose and layout

Builds the case list used by ensemble optimal control. The Cartesian grid spans state pairs (or gate targets), drift generators, power levels, combinations of resonance offsets, phase-cycle rows, and distortion rows. `catalog` is an `n_cases x 6` numeric array; its columns index those six dimensions in that order. `ens_sizes` is a `1 x 6` vector of their sizes in the same order. The offset-combination count is the product of the number of values in each offset channel, or 1 when there are no offset channels.

`control` must be the optimal-control structure produced by `optimcon.m`. The function checks for the catalog inputs expected there, including `ndrifts`, `pwr_levels`, `offsets`, `phase_cycle`, `distortion`, `ens_corrs`, and `budget`.

## Correlations and budget

Only independent target and power dimensions expand the catalogue. The original sizes remain in `ens_sizes`. Correlations in `control.ens_corrs` determine the linked indices:

- `rho_ens` numbers targets in member order before sampling, with drift varying fastest.
- `rho_drift` assigns the drift index to the target.
- `power_drift` assigns the drift index to the power level.
- `dist_drift` pairs each drift with the distortion row of the same index (one distortion row per drift), rather than forming all drift and distortion combinations.

Budgeting is applied after assigning correlated indices. A finite budget at most 1 is treated as a fraction of the correlated case count, rounded to a sample count and clamped to at least 1. Otherwise the budget is used as a case count. If the resulting budget is smaller than the catalog, a subset is selected with a fixed Twister seed; the caller's prior MATLAB RNG state is restored afterward.

The optional third output is a column of normalised case weights in catalog row order. Explicit drift weights are indexed by column two after assigning correlated indices; each drift must have the same number of retained rows, the retained mass must be positive, and stochastic subsampling is not allowed. These checks also apply when only the catalogue or its dimensions are requested; the case-weight vector is only built for the third output. Without explicit weights, retained rows share equal weight.

In gate mode the first catalog column indexes `control.gate_targets` instead of state pairs. With `rho_drift`, the target index equals the drift index.
