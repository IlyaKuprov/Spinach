# examples/kinetics/flux_asymmetric.m

- MATLAB implementation: [examples/kinetics/flux_asymmetric.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/kinetics/flux_asymmetric.m)

- Callable as the no-argument MATLAB function `flux_asymmetric()`; the function constructs its Spinach system and basis before acquisition.

## Purpose and model

Two `1H` sites exchange magnetisation by intermolecular flux at rates of 500 s⁻¹ from site 1 to site 2 and 2000 s⁻¹ in reverse. The coefficients `[2000 500]` weight the initial site-specific `L+` excitations, not substance concentrations. Detection is unweighted.

## Acquisition and observable

The calculation uses the full `sphten-liouv` basis (`bas.approximation=none`). `liquid` with the `@acquire` callback produces an NMR FID, detected with the `1H` `L+` coil. Acquisition uses an empty decoupling list, `offset=900`, `sweep=5000`, 512 points, and zero filling to 1024; the plotted axis is labelled in ppm and inverted. Exponential apodisation uses parameter 6, followed by a shifted FFT. `plot_1d` displays the real spectrum.

## Scope

The source header estimates a calculation time of seconds, not an independently measured runtime. No simulated spectral values or fit result are included in the source; no specific line shape, peak intensity, or fitted flux is claimed.

The example selects `'flux'` in `inter.relaxation`. The rates in `inter.flux_rate` and the intermolecular `inter.flux_type` define the flux contribution to `R`. The system retains the default single substance at unit concentration with no reaction records.
