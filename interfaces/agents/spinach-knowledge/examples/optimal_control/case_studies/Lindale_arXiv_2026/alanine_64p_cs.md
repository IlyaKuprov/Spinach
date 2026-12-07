# Shift-robust alanine transfer on an adaptive coil, with its shift response

The bottom Fig. 3 tier of [Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1) combines the adaptive coil and nine transmitter-shift pairs. The full quadrature has 129,600 physical cases; the HADES draw still has 800. The example is one self-contained file with the same structure as the [eight-point comparison](alanine_8p.md), an LBFGS limit of eight iterations, and a final stage for Fig. 4A.

That stage scores the HADES pulse on the full on-resonance 64-point ensemble (14,400 weighted cases) at each point of a chosen 29 × 29 scan: proton rows from −7 to +7 ppm and carbon columns from −52.5 to +52.5 ppm. The offsets added to the Zeeman generators are negative for positive transmitter shifts. One on-resonance offset pair is compiled and only its two live scalar values change between evaluations; there is no combined 841-point catalogue. The nine training offsets are marked. Transfer is signed and plotted relative to its maximum on the grid.

This is a Fig. 4A-style map with the 0.5 µs probe response of this benchmark, not a digitisation or a replication with the authors' waveform, the 0.4 µs rise time of their Fig. 4, and the SPINFORGE integrator. It does not use the 246 µs OC3 experiment of panels B and C.

The full-size example was not run. A reduced version was run (15 HADES iterations, no LBFGS, map on the nine training offsets), in which the mean of the map reproduced the shift-grid objective of the same pulse to rounding; single objective calls on the full ensemble take about a minute on 64 workers (see the [timing example](alanine_timing.md)). Neither establishes a fit time or an endpoint transfer.

Differences from the deposited benchmark, and the powder and RF quadratures: see the [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md).
