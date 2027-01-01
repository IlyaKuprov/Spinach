# examples/nmr_overtone/cpmas_glycine_accum.m

- Signature: `cpmas_glycine_accum()`
- Source: [examples/nmr_overtone/cpmas_glycine_accum.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_overtone/cpmas_glycine_accum.m)

## What this example models

This example calculates a simulated 14N-overtone/proton cross-polarisation accumulation profile for glycine under MAS as contact duration changes. Its source comment calls the powder grid rough and attributes the glycine quadrupolar-tensor data to O'Dell and Ratcliffe, DOI [10.1016/j.cplett.2011.08.030](https://doi.org/10.1016/j.cplett.2011.08.030). The wrapper does not load measured spectra.

The 14N–1H pair at 14.10220742 T has shifts of 32.4 and 0 ppm and coordinates [0 0 0] and [0 0 1] Å. The nitrogen quadrupolar coupling is 1.18 MHz with asymmetry 0.53 (`eeqq2nqi(1.18e6,0.53,1,[0 0 0])`).

Relaxation is damped, with diagonal retention, zero equilibrium, and `damp_rate=300` Hz. The basis is `sphten-liouv` with no approximation. The code disables Krylov and trajectory-level options. Its grid identifier is `rep_2ang_200pts_oct`, and the source comment describes the grid as a rough powder grid.

## MAS, RF preparation/detection, and acquisition axis

The `average` pulse method uses `rf_pwr` in rad/s, ordered 14N then 1H. Both `rf_frq` and the sweep endpoints are offsets in Hz subtracted from the signed 14N overtone frequency `−2γB₀/(2π)`. `slowpass` evaluates `npoints=256` frequencies directly, without an FFT or zero padding. To refine the spectrum, increase `npoints` and set `zerofill` to the same value for `plot_1d`.

The wrapper sets `theta=atan(sqrt(2))` and the rotor axis to `[sqrt(2/3) 0 sqrt(1/3)]`. It sets `rate=-19840` Hz, max rank 7, sweep `[4.4e4 5.2e4]`, averaging method, and `axis_units='kHz'`. The plotting window is 44 to 52 kHz.

The proton initial state and 14N coil state are each built from the corresponding `Lz` and `Lx` terms weighted by the magic-angle sine and cosine; the wrapper also defines matching 14N and proton operators. RF settings are `rf_pwr=2*pi*[55.0e3 35.1e3]/sin(theta)` and `rf_frq=48e3` Hz. Each nominal contact time from 10 to 100 microseconds in steps of 10 is rounded to the nearest complete carrier cycle. Each iteration calls `singlerot(spin_system,@overtone_cp,parameters,'qnmr')` and plots the real spectrum in one of ten panels.

## Scope and limits

The wrapper exposes the prepared/detected operators, MAS settings, RF parameters, contact-duration sweep, simulation call, and plotted spectra. It does not show the internal pulse program behind `@overtone_cp`, so pulse ordering, gradients, and receiver cycling are not inferred. The source comment estimates minutes of computation; no measured runtime or experimental comparison is reported.
