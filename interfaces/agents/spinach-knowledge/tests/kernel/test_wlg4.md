# tests/kernel/test_wlg4.m

`kernel/wlg4` runs the windowed LG4 sequence through `singlerot()` on one anisotropic proton in Zeeman Hilbert space, with `parameters.rf=100e3`, `parameters.window=4.6e-6` and `parameters.max_step=2e-6`. Three samples cover both alternating pulse pairs: the FID must be a finite, non-zero row with one sample per requested window. Multiplying `parameters.coil` by `1i` must multiply every sample by `-1i` exactly, because the receiver overlap conjugates the coil.
