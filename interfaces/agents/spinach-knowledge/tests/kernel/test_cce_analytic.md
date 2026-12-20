# tests/kernel/test_cce_analytic.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_cce_analytic.m)

## Purpose

Zero bath, isolated phase, and one-spin Hahn modulation.

## Behaviour

Checks the following named assertions in the source:

- `complex FID`.
- `one-spin Hahn formula`.
- `zero time is unity`.
- `empty bath phase`.
- `uncoupled bath`.

The test uses `new_test_result`, `test_true` and/or `test_close`; numerical tolerances and independent reference calculations are defined in the linked source.

## Inputs and outputs

```matlab
result=test_cce_analytic()
```

**Inputs**

- None; run with Spinach and its test libraries on the MATLAB path.

**Outputs**

- `result` — test-harness result with checks and diagnostics. On direct return, `result.status` remains `RUNNING`; `result.failures` lists failed checks and is empty if all passed. Use `run_tests` for final status; it prints `FAIL` for failed tests and throws an error if any selected test fails. Printed numerical metrics are not additional result fields.

## References

- [Source file on GitHub](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_cce_analytic.m)

Native calls use free_evolution and hahn_echo with the original complex phase, total-time mesh, analytic one-spin modulation, isolated observed-spin phase, and disconnected-bath assertions. The absolute pulse is a refocusing descriptor at 0.001 seconds; native raw pulse_applied metadata verifies exclusion before the timestamp and inclusion at equality. The independent manifold exponentials are unchanged.

Independent full-density exponentials also check absolute refocusing before, at, and after its timestamp for both eig and expm generalised propagation. The direct interval path applies its rotation only when that sample includes the pulse.

The absolute-time Hahn reference uses the fixed physical receiver: only samples containing the observed-spin inversion interchange the detected coherence. Both the analytic spin-manifold expression and independent full-density propagation verify the complex signal before, at, and after the pulse.

The projected FID test also uses a complex non-Hermitian coil and a preparation with imaginary coherence. With and without normalisation, it checks the signal against independent conditional exponentials and the absolute propagation estimate against the one-spin formula in units of machine epsilon. A complete retained bath remains valid when the positive-time estimates exceed the requested numerical budget.
