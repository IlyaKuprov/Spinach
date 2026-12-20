# tests/kernel/test_cce_isotopologues.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_cce_isotopologues.m)

## Purpose

H/D probabilities, actual Hilbert dimensions, and local sampling.

## Behaviour

Checks the following named assertions in the source:

- `Unequal independent weights`.
- `H/D physical multiplicities`.
- `Complex configuration averaging occurs after each result`.
- `Weighted species-specific exact FIDs`.
- `Correlated joint isotope weights`.
- `Sampling agrees within a declared five-sigma bound`.
- `Vacancies remove spins entirely`.
- `Enumeration ceiling exposed`.

The test uses `new_test_result`, `test_true` and/or `test_close`; numerical tolerances and independent reference calculations are defined in the linked source.

## Inputs and outputs

```matlab
result=test_cce_isotopologues()
```

**Inputs**

- None; run with Spinach and its test libraries on the MATLAB path.

**Outputs**

- `result` — test-harness result with checks and diagnostics. On direct return, `result.status` remains `RUNNING`; `result.failures` lists failed checks and is empty if all passed. Use `run_tests` for final status; it prints `FAIL` for failed tests and throws an error if any selected test fails. Printed numerical metrics are not additional result fields.

## References

- [Source file on GitHub](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_cce_isotopologues.m)

Public optional-field contracts are explicit in reused fixtures: irrelevant method, event, geometry, and legacy numerical options are removed rather than passed silently.

## Native interfaces

The registered test constructs configurations with `spin_bath(sys,inter,specification)` and propagates normalised numeric signals with `clexpn(spin_system,@free_evolution,p,'labframe')`. The observed physical ID and transition selector are explicit; the remaining physical spins form the bath; expansion controls are nested under `p.cce`. The independent isotope-specific analytic phase averages and all probability, dimension, RNG, sampling, and ceiling assertions are retained.
