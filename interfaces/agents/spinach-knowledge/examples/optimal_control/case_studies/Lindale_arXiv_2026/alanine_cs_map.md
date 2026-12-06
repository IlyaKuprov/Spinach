# examples/optimal_control/case_studies/Lindale_arXiv_2026/alanine_cs_map.m

[Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1), §2.5 and Fig. 4A.

`[raw,relative,h_ppm,c_ppm,fig]=alanine_cs_map(pulse_hz)` scores the 120 µs shift-robust L-alanine pulse on the full 64-point adaptive coil ensemble with the powder and paired rotor-phase quadrature. Supply the saved **input** to HADES (4 × 241, Hx, Hy, Cx, Cy, in Hz), not the bounded command or a filtered waveform. The model applies the voltage bound, probe filter, and spatial gain during scoring.

The 29 × 29 map uses proton rows (−7 to +7 ppm) and carbon columns (−52.5 to +52.5 ppm). The offsets added to the Zeeman generators are negative for positive transmitter shifts: −800 Hz/ppm for protons and −800(10.7084/42.57747892) Hz/ppm for carbon. Only the two live scalar offset values change between evaluations; there is no combined 841-point ensemble catalogue. The nine training offsets are marked, not omitted from the scan. Transfer is signed; the relative map divides by the largest positive transfer on the computed grid and is undefined (NaN) if the map has no positive transfer.

This is a Fig. 4A-style map for a supplied Spinach benchmark pulse, not a digitisation or a replication with the authors' waveform, 0.4 µs Fig. 4 rise time, and SPINFORGE integrator. It does not use the 246 µs OC3 experiment of panels B/C. The default calculation uses 64 process workers and 14,400 weighted cases at each grid point.

Powder and RF data: Lindale, Sarkar, and Reif, [arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1), from [SPINFORGE a119534](https://github.com/jacoblindale-dotcom/SPIN_FORGE/tree/a119534/SpinForge/Reference). The [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md) lists the original filenames.
