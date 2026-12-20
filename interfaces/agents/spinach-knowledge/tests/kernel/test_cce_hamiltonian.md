# tests/kernel/test_cce_hamiltonian.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_cce_hamiltonian.m)

## Purpose

Check arbitrary spin, ordering, rotations, retention, and fallback.

## Behaviour

Checks the following named assertions in the source:

- `dense propagator parity`.
- `transpose mutation rejected`.
- `nonsymmetric half cells`.
- `physical spin permutation`.
- `multiple observed spins`.
- `observed-spin-only subset`.
- `exterior expectation`.
- `physical distance cutoff`.
- `cutoff omission count`.
- `memory ceiling rejected`.
- `unsupported assumption rejected`.
- `rank-three fallback`.
- `fallback recorded`.
- `unsupported direct rejection`.

The test uses `new_test_result`, `test_true` and/or `test_close`; numerical tolerances and independent reference calculations are defined in the linked source.

## Inputs and outputs

```matlab
result=test_cce_hamiltonian()
```

**Inputs**

- None; run with Spinach and its test libraries on the MATLAB path.

**Outputs**

- `result` — test-harness result with checks and diagnostics. On direct return, `result.status` remains `RUNNING`; `result.failures` lists failed checks and is empty if all passed. Use `run_tests` for final status; it prints `FAIL` for failed tests and throws an error if any selected test fails. Printed numerical metrics are not additional result fields.

## References

- [Source file on GitHub](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_cce_hamiltonian.m)

## Native interface

Uses `cce_compile(spin_system,parameters,assumptions)` and retained `cce_hamiltonian` direct/stock engines. Native physical IDs and nested expansion policy replace the flat parameter structure; all Hamiltonian, propagator, ordering, retention, fallback, and memory assertions are preserved.
