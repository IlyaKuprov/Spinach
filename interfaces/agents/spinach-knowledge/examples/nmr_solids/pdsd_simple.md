# examples/nmr_solids/pdsd_simple.m

- Signature: `pdsd_simple()`
- Source: [examples/nmr_solids/pdsd_simple.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_solids/pdsd_simple.m)

## Purpose

Calculates a two-dimensional 13C PDSD spectrum for a four-spin HCCH fragment. The source estimates minutes of calculation time and notes that a GPU is much faster.

## Spin system and rotor sampling

The model has two 13C and two 1H spins at the four coordinates listed in the source, with scalar Zeeman entries `{20.0, 5.0, 2.0, 35.0}` in isotope order and `sys.magnet=21.1356`. The source does not state units for these values. It uses the full spherical-tensor Liouville basis (`sphten-liouv`, `approximation='none'`). The simulation calls `singlerot` with the PDSD callback, rate 10000, rotor axis `[sqrt(2/3), 0, sqrt(1/3)]`, spherical grid `rep_2ang_100pts_sph`, and maximum rank 11. No gradient is configured.

## Acquisition and processing

This is a 13C–13C correlation experiment. Carbon Ly evolves under proton decoupling during t1. Protons are irradiated during the 10 ms mixing period and decoupled during acquisition. The only receiver is 13C L+. Both dimensions use 256 points, a 10 kHz sweep, and zero-filling to 1024 points. The 1H and 13C offsets are 3150 and 6750 Hz, respectively.

In each cosine and sine FID returned by `singlerot`, rows index direct samples and columns index indirect increments. After squared-cosine apodisation in both dimensions, the example transforms dimension 1 (F2) and takes the imaginary part of each shifted transform. It combines these as `f1_cos-1i*f1_sin` (States), transforms dimension 2 (F1), and plots positive contours of the real spectrum.

Zero track elimination is explicitly enabled with `zte` in `sys.enable`.
