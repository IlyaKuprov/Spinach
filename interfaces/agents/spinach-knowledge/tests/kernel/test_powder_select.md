# Static powder grid selection tests

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_powder_select.m)

The imaginary channel of a two-component signal is the cube of the second Legendre polynomial. Its spherical mean is 2/35. A constant real component sets the peak to two, so a 10% relative tolerance accepts the equator but rejects the pole. A tighter absolute limit rejects both. This distinguishes a complex signal difference from a difference of magnitudes and checks that the search stops at the first match.

A short anisotropic proton acquisition checks the returned deviations against direct `powder` FIDs, including a zero-tolerance match. A request for separate crystallite signals must fail.
