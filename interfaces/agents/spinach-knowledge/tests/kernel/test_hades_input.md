# test_hades_input

Runs the compiler on malformed maps and optimiser parameters, checking field-name substrings. Nonempty training or check selections restricted to zero-weight rows must produce their respective positive-mass diagnostics. Separate cooperative calls exercise the HADES exclusion with default weights and the nonuniform-weight exclusion with L-BFGS.

Positive-budget HADES rejects integer coordinates from both an initial guess and a checkpoint. Zero-budget evaluation preserves the integer checkpoint; L-BFGS still reaches its own gradient check.

Run with `run_test('optimcon/hades_input')`.

An integer refresh count of ten must give a decay exponent of one tenth. Integer probe and step settings must allow fractional waveform arithmetic.
