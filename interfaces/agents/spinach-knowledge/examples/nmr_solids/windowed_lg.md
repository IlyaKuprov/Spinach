# examples/nmr_solids/windowed_lg.m

Compares the dominant magnitude-peak FWHM for two acquisition windows
and three transverse RF amplitudes in a three-proton powder under MAS.
The [windowed LG4](https://doi.org/10.1002/ijch.201300101) phase train
alternates two opposite-offset pulse pairs and detects after each free
window; it is not the PMLG5 phase train. Widths use the actual acquisition
dwell without chemical-shift scaling or added line broadening. They
describe the dominant spectral feature, not an isolated spin linewidth.

At each window the example sweeps the RF amplitude with
`singlerot(spin_system,@wlg4,parameters,'nmr')`. Each sample follows two
full turns about the effective field and one free window; their combined
duration sets the Fourier bin spacing. The width is interpolated only if
the spectrum brackets the peak's half-height on both sides.
