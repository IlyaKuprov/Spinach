# test_ens_zeros

Only the second and fourth distortion rows carry weight. They apply different RF gains, so the analytical weighted overlap and its gradient check that the evaluator uses the correct callback and Jacobian even with holes in the support. Replacing the fourth callback after setup changes the next objective.

The other two rows throw if evaluated. Activating them must surface the sentinel; checking only the numerical weighted mean would not prove the zero-weight propagations were skipped.

Run with `run_test('optimcon/ens_zeros')`.
