# examples/optimal_control/peak_rms_design.m

[Source](https://github.com/IlyaKuprov/Spinach/blob/main/examples/optimal_control/peak_rms_design.m)

A resonant one-proton transfer from longitudinal magnetisation to the x axis demonstrates a circular peak-RF limit and a total pulse-energy cap. The first sample is frozen; its energy is deducted before SQP varies the two transverse quadratures of the second sample. The objective is the physical GRAPE overlap, not a waveform penalty.

The known optima are a positive y pulse at the peak amplitude and, when the energy cap is quartered, a y pulse at half that amplitude. Both waveform comparisons use the SQP step tolerance on the peak RF scale. The example reports the RF norm in rad/s, energy in rad²/s, and fidelity, and checks that an already infeasible frozen sample is rejected.
