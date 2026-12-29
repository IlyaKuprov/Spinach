# tests/kernel/test_sle_xlk.m

Checks rank-two and rank-four potential coefficients against angular quadrature, including a non-diagonal diffusion tensor, reality, zero-mode cancellation, and cache reuse. The error maxima propagate NaNs to the finite-value checks.

A temporary copy of `sle_xlk` keeps both Wigner tables and coefficient records out of the installation. Reversing the mixed-rank potential after clearing private coefficient records tests the calculation rather than a hit on the sorted cache key. Marker insertion and truncation test cache reuse and recovery only in that private directory.

An integer scalar correlation time is compared directly with its real-valued counterpart.
