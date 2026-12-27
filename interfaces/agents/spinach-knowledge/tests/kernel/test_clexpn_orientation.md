# tests/kernel/test_clexpn_orientation.m

Registered test `kernel/clexpn_orientation` covers native single-orientation and grid calls, weighted and per-orientation outputs, both averaging orders, shared sampled spin states, preservation of bounds and masks, and checkpoint restrictions.

A bounded two-point echo tests cancellation against a same-sign control, shared draws, strict rejection, and the distinction between a truncated baseline and an exact final record.

Additional checks compare every orientation-resolved amplitude, error bound, and validity mask against direct clexpn calls; compare serial and cluster-parallel composition bitwise; run composition inside an existing worker with serial inner scheduling; and verify that rotation changes an anisotropic Zeeman pump selection and the corresponding independently evaluated responses.

Run in a fresh Matlab session or with an existing two-worker process pool. The test closes only the pool it starts; it constructs spin systems on a worker when borrowing a pool so that client-side `create` cannot replace it.
