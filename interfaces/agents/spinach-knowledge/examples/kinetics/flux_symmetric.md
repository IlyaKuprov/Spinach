# examples/kinetics/flux_symmetric.m

- MATLAB implementation: [examples/kinetics/flux_symmetric.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/kinetics/flux_symmetric.m)

- Callable as the no-argument MATLAB function `flux_symmetric()`; it constructs the Spinach system and basis before acquisition.

## Purpose and model

Two `1H` sites exchange magnetisation by intermolecular flux at rates of 2000 s⁻¹ in both directions. The coefficients `[1 1]` weight the initial site-specific `L+` excitations, not substance concentrations. Detection is unweighted.

## Acquisition and observable

The full `sphten-liouv` basis is used (`bas.approximation=none`). The function passes the system, `@acquire` callback, and NMR parameters to `liquid`, with the `1H` `L+` coil and no decoupled spins. Acquisition uses `offset=900`, `sweep=5000`, 512 points, and zero filling to 1024; its plotted axis is labelled in ppm and inverted. The FID is exponentially apodised with parameter 6, transformed with a shifted FFT, and its real spectrum is plotted with `plot_1d`.

## Scope

The source header estimates a calculation time of seconds; this is not a measured runtime. The file specifies a symmetric flux setup rather than a fitted exchange result, and it contains no numerical spectrum from which to report peak positions or intensities.

The example selects `'flux'` in `inter.relaxation`. The rates in `inter.flux_rate` and the intermolecular `inter.flux_type` define the flux contribution to `R`. The system retains the default single substance at unit concentration with no reaction records.
