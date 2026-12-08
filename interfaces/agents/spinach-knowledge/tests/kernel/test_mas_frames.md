# tests/kernel/test_mas_frames.m

The registered test `kernel/mas_drift_frames` uses coupled nitrogen-15 and
carbon-13 to check an ordered pair of numerical rotating frames under
magic-angle spinning. It compares one phase-shifted midpoint with an independent
orientation calculation, allowing for subtraction and restoration at the
laboratory carrier scale. Unequal crystallite weights must divide equally
between the initial phases, and the drift must repeat after a rotor period.

For a single nitrogen with axial shielding, the legacy and explicit second-order
drifts must agree exactly at the second tick of the first ensemble member. First
and second orders must differ by more than carrier roundoff at that same tick.
