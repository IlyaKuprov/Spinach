# tests/kernel/test_cce_convergence.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_cce_convergence.m)

## Purpose

Independent order/time ladders, resource exhaustion, and held-out checks.

## Behaviour

Checks the following named assertions in the source:

- `independent ladder success`.
- `independent work accounting`.
- `unchanged physics`.
- `resource cap`.
- `missing times refusal`.
- `held-out sampling requirement`.
- `held-out check execution`.
- `invalid coverage cannot converge`.

The test uses `new_test_result`, `test_true` and/or `test_close`; numerical tolerances and independent reference calculations are defined in the linked source.

## Inputs and outputs

```matlab
result=test_cce_convergence()
```

**Inputs**

- None; run with Spinach and its test libraries on the MATLAB path.

**Outputs**

- `result` — test-harness result with checks and diagnostics. On direct return, `result.status` remains `RUNNING`; `result.failures` lists failed checks and is empty if all passed. Use `run_tests` for final status; it prints `FAIL` for failed tests and throws an error if any selected test fails. Printed numerical metrics are not additional result fields.

## References

- [Source file on GitHub](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_cce_convergence.m)

## Native contract

Native convergence uses an explicit registered experiment and assumptions in `[answer,diagnostics]=cce_converge(spin_system,parameters,pulse_sequence,assumptions)`. Its independent native-path ladders preserve the original baseline, work cap, held-out seed requirement, shared-time coverage, and numerical validity. Agreement between later refinements never certifies an inaccurate baseline.

Four native-boundary checks reject NaN, infinity, fractional values, and text in an order ladder before any baseline evaluation. The original finite-bath order-three refinement remains accepted.

The analytical Hahn ladder compares the weighted singleton and pair echoes with direct evaluations. Both the baseline and the independent check reject unsummed output.
