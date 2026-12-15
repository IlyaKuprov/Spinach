# Local Carr–Purcell echo

`kernel/cce/lcce_echo.m` projects the declared hyperfine tensors and the
secular proton point dipoles onto one field direction and evaluates the
raw powers prepared by `lcce_compile`. Pulse times are fractions of the
total echo time. Absolute magnitudes accumulate in logarithms; odd powers
retain the signs of real echoes. Exact zero denominators are masked, not
replaced. Nearly singular overlap factors can still amplify roundoff.

The second output is deliberately **not** a factorisation of the first.
Each distinct maximal neighbourhood contributes its *raw* echo to its
first generating proton; duplicates are unity. For the archived distance
observable, multiply these traces within radial bins before averaging
them over orientations. Short pairs added outside maximal neighbourhoods
and overlap-division factors affect the total echo only.
