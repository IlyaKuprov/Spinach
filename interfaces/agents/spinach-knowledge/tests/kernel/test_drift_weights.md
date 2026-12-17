# tests/kernel/test_drift_weights.m

[Source](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_drift_weights.m)

The registered test `kernel/optimcon_weights` checks weighted optimal control against six separate one-spin calculations: two drifts, each with its matched power and three equally weighted resonance offsets. The physical fidelities of the drifts must be far enough apart that even the closest tested mixtures have disjoint numerical tolerance intervals.

The test compares the ensemble fidelity, waveform gradient, Hessian, and mean forward trajectory with explicit sums for 1:3, 1:1, and 1:0 drift weights. Ordinary waveform penalties are included but not reweighted. Individual trajectories must retain their catalogue order and scale, including after sorting the cases by drift for worker evaluation. Explicit uniform weights must reproduce the default fidelity and derivatives exactly. Stochastic budgets with explicit weights, all-zero weights, an incorrect count, and a multi-element row are rejected.
