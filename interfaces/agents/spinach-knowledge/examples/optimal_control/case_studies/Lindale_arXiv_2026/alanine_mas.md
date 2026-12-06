# Spinning methyl transfer in alanine

Builds the four-spin, high-field proton/carbon Hilbert-space benchmark of [Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1). Physical weights require the same initial rotor phase in the drift and transmit map. Bound the two RF channel magnitudes before the exponential probe response and complex spatial gains; do not use coil weights to scale the transmit amplitude.

The input waveform is in Hz before hardware mapping. The source is the unnormalised sum of three proton z operators; the carbon x detector is divided by its squared Hilbert norm. These choices preserve the signed magnetisation transfer rather than introducing unit-norm state factors. The native secular proton flip-flop coefficient is twice that of the deposited model.

The [source example](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/alanine_mas.m) explains the shared rotor-phase, coil normalisation, and seed differences from SPINFORGE. The fixed monitor uses the nearest-to-zero entry on each transmitter-shift axis, not necessarily the middle index.

Powder and RF quadratures: see the [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md).
