# tests/kernel/test_step_sparse_gpu.m

Verifies small-Hilbert `step` propagation using actual E8/E8 spin operators and independent angular-momentum rotation identities. Real and complex Hermitian generators are tested with sparse/full CPU inputs, GPU promotion, existing GPU inputs, numeric and cell states, and zero duration. The propagated output must preserve the input shape and whether the input is a cell array. CPU comparisons remain active without a GPU; unavailable GPU checks are explicitly reported as skipped. The function returns a standard regression result and is registered as `kernel/step_sparse_gpu`.

Direct calls to `propagator` also check the small-matrix GPU exponential against the CPU reference, including output residency.
