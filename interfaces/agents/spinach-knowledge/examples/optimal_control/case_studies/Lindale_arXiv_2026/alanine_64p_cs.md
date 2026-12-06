# Shift-robust alanine transfer on an adaptive coil

The bottom Fig. 3 tier of arXiv:2612.01801v1 combines the adaptive coil and nine transmitter-shift pairs. The full quadrature has 129,600 physical cases; the HADES draw still has 800. Pass the returned `hades_input_hz` to `alanine_cs_map` to evaluate the trained pulse between and beyond the nine design points.

Powder and RF data: Lindale, Sarkar, and Reif, [arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1), from [SPINFORGE a119534](https://github.com/jacoblindale-dotcom/SPIN_FORGE/tree/a119534/SpinForge/Reference). The [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md) lists the original filenames.
