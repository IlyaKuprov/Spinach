# tests/kernel/test_dnp_fft.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_dnp_fft.m)

`test_dnp_fft()` checks: Complete electron-proton steady-state frequency scans in both Liouville bases, signed offsets, multiple coils, and odd/even phase grids. Both FP methods reject driven one- and two-point grids. Implicit GMRES is compared with explicit backslash starting at three points, and matrix GMRES is checked against one-point zero-drive equilibrium; direct FP and LvN behaviour is checked with the polyadic enable switch on and off. It returns the standard Spinach regression-result structure.
