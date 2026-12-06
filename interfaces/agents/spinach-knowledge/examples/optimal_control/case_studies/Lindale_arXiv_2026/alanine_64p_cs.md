# Shift-robust alanine transfer on an adaptive coil

The bottom Fig. 3 tier of [Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1) combines the adaptive coil and nine transmitter-shift pairs. The full quadrature has 129,600 physical cases; the HADES draw still has 800. Pass the returned `hades_input_hz` to `alanine_cs_map` to evaluate the trained pulse between and beyond the nine design points.

The full-size optimisation was not run. Validation was limited to reduced checks and individual objective calls in the underlying model (see [timing probe](alanine_timing.md)); these do not establish fit time or endpoint transfer.

See the [shared model](alanine_mas.md) for differences from the deposited benchmark. Powder and RF quadratures: see the [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md).
