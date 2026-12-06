# test_hades_spin

Starting from zero RF, eight HADES iterations optimise a one-second, drift-free Sy pulse. The final Sz to Sx overlap must exceed 0.995 and match sin(x) within 10⁻¹² for the returned scalar waveform x.

A second optimisation trains on two groups at powers 0.8 and 1.2. Its reported final overlap must match the 1:3 weighted mean of the two independently known rotations, not the last training group alone.

Run with `run_test('optimcon/hades_spin')`.
