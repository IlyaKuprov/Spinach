# test_hades_input

Runs the compiler on malformed maps and optimiser parameters, checking that errors name the setting rather than accepting unrelated failures. Separate cooperative calls exercise the HADES exclusion with default weights and the nonuniform-weight exclusion with L-BFGS.

Run with `run_test('optimcon/hades_input')`.
