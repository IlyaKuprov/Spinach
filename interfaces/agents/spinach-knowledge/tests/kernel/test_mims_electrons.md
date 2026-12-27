# Mims ENDOR electron selection

Run `run_test('kernel/mims_electrons')` to check that the echo and ideal
sequences reject proton, mixed, and out-of-range microwave selections.
A spin-one electron tests multiplicity support. With no free evolution,
the three microwave rotations leave transverse magnetisation. An empty
RF grid tests the ideal sequence's validation before its early return.
