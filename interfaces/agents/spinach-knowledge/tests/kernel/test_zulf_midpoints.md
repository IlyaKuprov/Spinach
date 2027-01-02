# Midpoint propagation in zero-field NMR

A scalar-coupled proton and carbon-13 pair evolves under a field that decays by two exponential time constants. The different magnetogyric ratios make the Zeeman and coupling generators noncommuting, so the first quadrature sample after the pulse is sensitive to the field history.

The reference propagates thermal equilibrium by dense matrix exponentials at the analytic midpoint fields and applies the gamma-weighted pulse and receiver. For both one and four dwells, the first sample from `zulf_abrupt` must agree to within a relative error of `1e-8`. This checks the discrete propagation rule, not the accuracy of a coarse grid relative to continuous evolution.
