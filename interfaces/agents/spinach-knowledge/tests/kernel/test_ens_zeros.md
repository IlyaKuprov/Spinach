# test_ens_zeros

Only the second and fourth distortion rows carry weight. They compose an offset and a gain in opposite orders, so the analytical weighted overlap and its gradient check that the evaluator uses the correct callback and Jacobian even with holes in the support. Replacing the gain in the fourth row after setup changes the next objective.

The other two rows throw if evaluated. Activating them must surface the sentinel; checking only the numerical weighted mean would not prove the zero-weight propagations were skipped.

Run with `run_test('optimcon/ens_zeros')`.
