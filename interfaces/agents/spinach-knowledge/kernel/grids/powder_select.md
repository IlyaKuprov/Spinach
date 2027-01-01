# Selecting a quadrature for a static powder signal

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/grids/powder_select.m)

Use `[grid,deviations]=powder_select(spin_system,pulse_sequence,parameters,assumptions)` before a series of `powder` calculations at the same acquisition settings. Use the normal `parameters.grid` as an independently checked reference. Put candidate names or explicit grid structures in a cell row `parameters.trial_grids`, cheapest first if cost is the objective. Weights have the same meaning as in `powder`; they are not renormalised.

For `parameters.grid_tol=[a r]`, selection stops at the first trial whose maximum absolute difference from the reference is at most `a+r*max(abs(reference(:)))`. The comparison is across all samples of the complex signal, before any subsequent plotting or processing. Use a positive absolute allowance near a null. The sequence must return a non-empty finite floating-point array of the same size on the same physical axes. Per-orientation output is not comparable between grids.

The selected grid is returned as supplied, ready to assign to `parameters.grid`. An empty result means none passed. The row of deviations contains one entry per attempted trial, in signal units. The cost is one reference calculation plus one per attempted trial. Agreement is not an absolute accuracy bound: related grids can share a bias. Before fixing the grid for a fit, check representative parameter extremes as well as the starting point.
