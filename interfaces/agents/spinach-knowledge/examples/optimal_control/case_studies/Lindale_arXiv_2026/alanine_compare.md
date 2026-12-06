# Time-resolved HADES and LBFGS comparison

Runs the two optimisers from the same physical input. HADES uses Hz coordinates, while LBFGS uses 100 kHz per coordinate for numerical scaling. Both curves show signed transfer on the HADES monitor rather than comparing stochastic training scores with full-ensemble LBFGS scores. Each optimiser uses one external wall clock: its starting pulse is plotted at zero and its returned pulse at termination. HADES includes its in-run monitor evaluations and final full evaluation; an unscheduled endpoint is rescored offline. The LBFGS report selects accepted trial waveforms for offline scoring. HADES monitor indices are checked against the completed batch schedule before pairing scores with timestamps. Interrupting a fit leaves its log at the printed path. Final scores are reported independently on the complete physical ensemble.

Use `alanine_compare(coil,offsets,[hades_iterations lbfgs_iterations],workers)` to change the two iteration budgets without editing the case study. The `hades_input_hz` result feeds the shift map directly, before the RF bound and coil response.

Powder and RF data: Lindale, Sarkar, and Reif, [arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1); see the [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md).
