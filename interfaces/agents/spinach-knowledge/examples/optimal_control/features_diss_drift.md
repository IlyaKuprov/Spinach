# examples/optimal_control/features_diss_drift.m

[Stable source link](https://github.com/IlyaKuprov/Spinach/blob/main/examples/optimal_control/features_diss_drift.m) · [Background paper](http://dx.doi.org/10.1016/j.jmr.2011.07.023)

## Spin model and objective

The transfer is from longitudinal Hα (spin 2) to carbonyl carbon (spin 5). In order, the spins are N(i), HA, CA, CB, C′ and N(i+1); the shifts are [119.79, 4.26, 57.32, 27.71, 177.25, 115.55] ppm at 9.4 T. The [BMRB filtered glutamine Hα mean](https://bmrb.io/ref_info/csstats.php?restype=aa&set=filt) supplies a representative shift, not a residue assignment.

The one-bond couplings in Hz are N–CA −11, HA–CA 140, CA–CB 35, CA–C′ 55 and C′–N(i+1) −15. The seven two-bond terms are rounded signed medians from [Schmidt et al.](https://doi.org/10.1002/prot.22672), BMRB entries 16581–16584. In Hz these are N–HA +0.71, N–CB −0.35, N–C′ −0.06, HA–CB −4.6, HA–C′ −4.5, CA–N(i+1) −8.2 and CB–C′ −0.41. This is a representative two-bond model; no backbone torsion is specified for longer-range couplings.

Relaxation is included in the drift using the `t1_t2` model, zero equilibrium, and diagonal retention. The six R1 rate entries are 1.0; the R2 entries in site order are [50, 1, 1, 1, 100, 50]. The source does not annotate units for these rate arrays. A sphten-liouv `IK-0` basis with `inter_level=4` applies the source's four-spin-correlation truncation. The drift is `hamiltonian + 1i*relaxation`, with the proton carrier set from the HA shift and the carbon and nitrogen carriers at 10000 and −4800 Hz. Each isotope also has an offset ensemble at −100, 0, and +100 Hz.

## Pulse optimisation and test

There are three RF channels and six quadrature controls (Lx/Ly for 1H, 13C, and 15N). The 500-slice pulse uses 40 μs per slice (20 ms total), five RF levels `2π×linspace(900,1100,5)` rad/s, LBFGS GRAPE, at most 500 iterations, and the `NS` penalty with weight 0.01. Diagnostic plots are configured for correlation order, local-per-spin content, amplitudes, and spectrogram. The random initial waveform is seeded with 0.25 on the first 20 1H-y samples and the final 21 13C-y samples.

After optimisation the pulse is scaled by the mean power level and applied to the nominal spin model with `shaped_pulse_xy` (`expv-pwc`). The reported observable is the real overlap `rho_targ' * rho`. This is one simulated test propagation, not a reported ensemble-averaged score; the source prints the score at run time but records no numerical value in the file. No hardware result is claimed.
