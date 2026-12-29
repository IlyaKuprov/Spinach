# test_ens_weights

A one-second rotation about Sy at powers 1 and 2 has overlaps sin(x) and sin(2x). The reference combines them with masses 1 and 3 and differentiates analytically twice. Multiplying both masses by seven must change neither the physical triplet nor the separate 0.4x² penalty and its derivatives. For two slices the full physical Hessian is proportional to the outer product of the slice durations, whereas the mean-square penalty has no mixed derivative.

Run with `run_test('optimcon/ens_weights')`.

Integer counts of one and three must give the same analytical fidelity, gradient and Hessian as fractional weights of one quarter and three quarters.
