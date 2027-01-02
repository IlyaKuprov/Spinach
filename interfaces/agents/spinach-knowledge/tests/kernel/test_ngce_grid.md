# tests/kernel/test_ngce_grid.m

For a single proton, a triangular fluctuation along the static field gives a transverse rate equal to its squared peak amplitude times the correlation time. Opposite signs give zero trajectory mean without cancelling relaxation. At 16 and 256 steps per correlation time the trapezium rule integrates the triangle exactly in exact arithmetic.

Of 42 stripes, 14 have unit peak magnitude and 28 have half that magnitude in rad/s. The squared amplitudes have mean 1/2 and population variance 1/8. The expected transverse standard error is therefore `tau/sqrt(8*41)` in numerical SI units. The grid `tau/62` resolves the mean exactly but not the weaker stripe rate, distinguishing rounding of the mean from rounding of individual stripes.
