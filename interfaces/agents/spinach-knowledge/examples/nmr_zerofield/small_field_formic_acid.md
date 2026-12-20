# examples/nmr_zerofield/small_field_formic_acid.m

## Experiment represented and source-label discrepancy

This small-field NMR example for 13C-labelled formic acid is set to reproduce Figure 2 of [the cited Physical Review Letters paper](https://doi.org/10.1103/PhysRevLett.107.107601). The spin model contains one 1H and one 13C. The script computes a simulated signal; it does not import measured data.

## Spin model and acquisition

The code sets sys.magnet to 1.76e-7 T and defines one 1H–13C scalar coupling of 221 Hz. It does not set a temperature. The basis is zeeman-hilb with approximation none. Acquisition uses a 600 Hz sweep, 8196 points, and 16384 zero-fill points. The frequency axis is in Hz without inversion. 1H is the zero-offset channel and the reference for the π/2 pulse. Excitation and uniaxial detection include all 1H and 13C nuclei, each weighted by its magnetogyric ratio relative to 1H. No gradient or chirp schedule is specified.

Spinach builds the spin system and basis, then liquid propagates it with zerofield in the lab frame. The FID is mean-subtracted and exponentially apodised with parameter 12, followed by a shifted FFT using the zero-fill length and a plot of the real spectrum. The source header estimates a calculation time of seconds.

## Source

[MATLAB example](https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_zerofield/small_field_formic_acid.m)