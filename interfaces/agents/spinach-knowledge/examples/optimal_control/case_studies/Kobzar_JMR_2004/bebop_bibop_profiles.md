# examples/optimal_control/case_studies/Kobzar_JMR_2004/bebop_bibop_profiles.m

[Source](https://github.com/IlyaKuprov/Spinach/blob/main/examples/optimal_control/case_studies/Kobzar_JMR_2004/bebop_bibop_profiles.m) · [Kobzar et al., J. Magn. Reson. 170, 236–243 (2004)](https://doi.org/10.1016/j.jmr.2004.06.017)

Simulates two original author-deposited single-spin Cartesian waveforms: a 337.5 µs BEBOP excitation pulse (longitudinal to transverse x magnetisation) and a 307.5 µs BIBOP inversion pulse (longitudinal magnetisation reversed). The [excitation](https://www.ioc.kit.edu/luy/186.php) and [inversion](https://www.ioc.kit.edu/luy/227.php) files contain RF quadratures in Hz and 0.5 µs slice durations in seconds. Their peak RF amplitudes are 10 kHz.

Run `bebop_bibop_profiles()` without inputs or outputs. Both pulses are simulated at 200 offsets from −10 to +10 kHz and 50 RF scale factors from 0.8 to 1.2. This grid differs from the waveform headers’ `nodcheck=100`. The figure shows the original quadratures and the two local 200-by-50 transfer-efficiency arrays as maps with offset on the horizontal axis and RF scale on the vertical axis. These are simulated state-transfer scores, not experimental data.
