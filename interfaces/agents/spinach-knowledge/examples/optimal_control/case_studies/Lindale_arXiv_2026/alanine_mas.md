# Spinning methyl transfer in alanine

Builds the four-spin, high-field proton/carbon Hilbert-space benchmark of arXiv:2612.01801v1. Physical weights require the same initial rotor phase in the drift and transmit map. Bound the two RF channel magnitudes before the exponential probe response and complex spatial gains; do not use coil weights to scale the transmit amplitude. Original powder and coil data are described in the example’s `data/README.md`.

The input waveform is in Hz before hardware mapping. The source is the unnormalised sum of three proton z operators; the carbon x detector is divided by its squared Hilbert norm. These choices preserve the signed magnetisation transfer rather than introducing unit-norm state factors. The active nuclear Hamiltonian uses native secular flip-flops.
