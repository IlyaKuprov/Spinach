# tests/interfaces/test_pulseq.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/tests/interfaces/test_pulseq.m)

Run `run_test('interfaces/pulseq')` for synthetic Pulseq 1.4.1
files. Independent RF and receiver quarter turns test complex quadrature.
A single dwell tests the absolute clock, including the preceding idle tail.
Reversing a trapezoid tests the sign of the phase ramp at +64 mm; a
uniform slab tests spatial convergence against its analytic integral.

The coupled-proton check compares the full trace against independent
spin-space exponentials, including the chemical shift in the gradient
interaction. Successive ramp step halvings test second-order convergence.
Malformed shape references, truncated runs, ADC overrun, non-zero offset
and an extension ID must fail during import.
