# Time-resolved HADES and LBFGS comparison

Runs the two optimisers from the same physical input. HADES uses Hz coordinates, while LBFGS uses 100 kHz per coordinate for numerical scaling. Both curves show signed transfer on the HADES monitor rather than comparing stochastic training scores with full-ensemble LBFGS scores. The LBFGS optimiser report selects accepted trial waveforms, which are rescored after timing. Final scores are reported independently on the complete physical ensemble.

Use `alanine_compare(coil,offsets,[hades_iterations lbfgs_iterations],workers)` to change the two iteration budgets without editing the case study. The `hades_input_hz` result feeds the shift map directly, before the RF bound and coil response.

Powder and RF data: Lindale, Sarkar, and Reif, [arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1), from [SPINFORGE a119534](https://github.com/jacoblindale-dotcom/SPIN_FORGE/tree/a119534/SpinForge/Reference). The [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md) lists the original filenames.
