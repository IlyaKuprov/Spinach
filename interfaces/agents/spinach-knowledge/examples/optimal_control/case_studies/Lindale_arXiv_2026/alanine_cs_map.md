# examples/optimal_control/case_studies/Lindale_arXiv_2026/alanine_cs_map.m

[Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1), §2.5 and Fig. 4A.

`[raw,relative,h_ppm,c_ppm,fig]=alanine_cs_map(pulse_hz)` scores a supplied 120 µs L-alanine pulse on the full 64-point adaptive coil ensemble with the powder and paired rotor-phase quadrature. Supply the saved **input** to HADES (4 × 241, Hx, Hy, Cx, Cy, in Hz), not the bounded command or a filtered waveform. The model applies the voltage bound, probe filter, and spatial gain during scoring.

The chosen 29 × 29 scan uses proton rows (−7 to +7 ppm) and carbon columns (−52.5 to +52.5 ppm). The offsets added to the Zeeman generators are negative for positive transmitter shifts, with conversion factors taken from the shared model. Only the two live scalar offset values change between evaluations; there is no combined 841-point ensemble catalogue. The nine reference training offsets are marked, irrespective of where the supplied pulse was trained. Transfer is signed; the relative map divides by the largest positive transfer on the computed grid and is undefined (NaN) if the map has no positive transfer.

This is a Fig. 4A-style map using the Spinach benchmark's 0.5 µs probe response, not a digitisation or a replication with the authors' waveform, 0.4 µs Fig. 4 rise time, and SPINFORGE integrator. It does not use the 246 µs OC3 experiment of panels B/C. The default calculation uses 64 process workers and 14,400 weighted cases at each grid point.

The full-size map was not run. Reduced checks and individual objective calls in the underlying model were tested; neither constitutes a timing or validation of the complete scan.

Powder and RF quadratures: see the [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md).
