# examples/nmr_spen/idosyzs_test_1.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_spen/idosyzs_test_1.m)

- Signature: idosyzs_test_1()

## Purpose

Models diffusion attenuation during soft pulses in a simplified Zangger–Sterk pure-shift iDOSY sequence. The sequence and modified Stejskal–Tanner fit are described in [the cited Journal of Magnetic Resonance paper](https://doi.org/10.1016/j.jmr.2019.02.010). The source estimates seconds on an NVIDIA Tesla A100 and substantially longer on CPU.

## Spin system and spatial selection

The model is one 1H at field parameter 11.7426, with shift value 4.6 and a reference diffusion coefficient of 18 × 10⁻¹⁰ m²/s. The sample length is 0.015 m, represented by 4000 points with a 7-point periodic derivative stencil. Relaxation phantoms and operators are empty. The initial Lz state occupies the central 2000 spatial points with 1000-point zero margins on both sides; detection uses a uniform L+ phantom.

## Sequence, encoding, and fit

The 45 ms Gaussian inversion pulse uses 100 samples of `gaussian_1000.pk` at zero phase. The nominal flip angle `rf_phi` is π rad and scales the RF amplitude. The transmitter offset is 2500 Hz and the Zangger–Sterk selection gradient is 0.0053 T/m. The example runs `idosyzs` for 20 diffusion gradients G from 0.01 to 0.40 T/m, with gradient duration δ = 0.002 s and diffusion delay Δ = 0.1 s.

The intensities are normalised to the first point and fitted to A exp[−D(γδ)²(Δ−δ/3)(G−G₀)²]. Here γ is the proton angular magnetogyric ratio in rad/(s T), the first output of `spin('1H')`. The fit parameters are amplitude A = `x(1)`, scaled diffusion coefficient `x(2)` giving D = `x(2)` × 10⁻¹⁰ m²/s, and gradient shift G₀ = `x(3)` in T/m. The example plots the simulated points and fitted curve and reports D and G₀.
