# examples/nmr_spen/ufmq_2spin.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_spen/ufmq_2spin.m)

- Signature: `ufmq_2spin()`
- Credits: Maria Grazia Concilio, Ilya Kuprov, and Jean-Nicolas Dumez.

## Experiment and spin model

This is a simulated 2Q ultrafast MaxQ NMR spectrum for two coupled protons with diffusion. At 14.1 T the 1H shifts are 0.50 and 0.15 ppm and the scalar coupling is 8.0 Hz. The source selects coherence order +2 and uses the full sphten-liouv basis. It specifies no relaxation phantom or relaxation operator, and its flow field is zero. The uniform initial phantom is longitudinal 1H magnetisation; detection is transverse 1H coherence. No measured signal is imported.

## Spatial encoding and acquisition

The sample is 0.015 m long with 500 spatial points and derivative setting `parameters.deriv={'period',7}`. The diffusion coefficient is 18e-10 m^2/s. Acquisition uses the 1H channel, zero offset, 6.0e-6 s dwell, 120 points, and 50 loops. The acquisition gradient amplitude follows from the 1H gyromagnetic ratio, the 720 µs readout duration, and the full gradient excursion `k_max = npoints/dims` (8000 cycles/m). After prephasing, detection precedes each negative gradient step, so the readout contribution to k is (60 − j)/0.015 cycles/m for j = 0,…,119. The peak sampled |k| is 4000 cycles/m.

The encoding uses 500 pulse points and 40 WURST cycles, with Te=0.015 s, bandwidth 15000 Hz, gradient Ge=0.023 T/m, and chirp type wurst. The source sets a 0.041 s delay and calls `imaging` with `@ufmq` to produce the simulated data.

## Signal display and limits

The imaginary part of the simulated k-space echo array is plotted against its t2-point and k-space-point indices. The conventional dimension is Fourier transformed with a shift along dimension 2; the magnitude is then plotted in ppm for the two 1H spins. The source estimates minutes on an NVIDIA Tesla A100 and much longer on CPU; this is not a reproduced timing. No DOI, imported measurement, or experimental validation is specified in the example.
