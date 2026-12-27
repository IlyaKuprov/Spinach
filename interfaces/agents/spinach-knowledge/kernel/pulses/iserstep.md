# kernel/pulses/iserstep.m

[Source on GitHub](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/pulses/iserstep.m) · [Spin Dynamics Wiki: iserstep.m](https://spindynamics.org/wiki/index.php?title=iserstep.m) · [Iserles et al. paper (DOI)](http://dx.doi.org/10.1088/0305-4470/39/19/S07)

Signature: `rho_b=iserstep(spin_system,{L,t,method},rho_a,dt)`

## Purpose and inputs

Takes one Lie-equation time step for a generator that may depend on both time and the current state. The generator handle `L(t,rho)` returns an operator in rad/s for `d_rho/d_t = -i*L(t,rho)*rho`. `t` is the start time in seconds, `dt` is the step duration in seconds, and `rho_a` and `rho_b` are the input and end-of-step state vectors. `spin_system` supplies the Spinach system used by `step`.

The second argument is a three-element cell array containing the function handle, start time, and method name. Supported methods are `'PWCL'`, `'LG2'`, `'LG4'`, `'LG4A'`, `'RKMK4'`, `'RKMK-DP5'`, `'RKMK-DP8'`, and `'RKMK-RKF45'`. The source describes `LG4` as a good balance of efficiency and numerical accuracy.

## Time sampling performed by each call

Each call advances one supplied interval `dt`; it does not create a pulse waveform or run an outer time loop. `PWCL` evaluates `L` at the left time and input state, then holds that generator constant for the step. `LG2` estimates a midpoint state by a half-step, evaluates the midpoint generator, and propagates the full step with it. `LG4` and `LG4A` use Lie-group stages within the interval. The RKMK family evaluates stage generators at tableau nodes `t+c(n)*dt` and their corresponding stage states; the named DP5, DP8, and RKF45 tableaus define those nodes and weights. The source advances one supplied `dt` per call; pulse dependence can be encoded in `L(t,rho)`, but there are no separate pulse phase/amplitude fields. It contains no plotting or file-writing/export operation.

Validation requires the three-element cell, a function handle, numeric scalar start time, a supported character method, numeric `rho_a`, and numeric scalar `dt`. The source does not impose a finite/positive check on `dt`.

## LG4 with state feedback

For smooth prescribed generators, the three samples give fourth-order
global accuracy. With feedback, the frozen left generator predicts the
midpoint state only to local error O(dt²). This can perturb the midpoint
generator by O(dt²) and the final step by O(dt³), giving second-order
global accuracy. Even commuting generators show the difference: starting
at x=1, both x′=−x² and x′=−x/(1+t) have solution x=1/(1+t), but only
the former feeds a predicted state back into the generator. Use `LG4A`
for fourth-order accuracy with smooth state feedback.

## RKMK4 state feedback

For the algebra generator `A=-1i*L`, let `A1` be its initial value and
`A2` and `A3` the successive midpoint samples. The second midpoint and
endpoint states use exponents `h*A2/2-h^2*[A1,A2]/24` and
`h*A3-h^2*[A1,A3]/6`, respectively, with `h=dt`. The different weights
matter for fourth-order accuracy when the generator depends on the
propagated state. Prescribed time-only fields cannot test these weights
because the stage states do not affect their generator samples.

## LG4A structure and order

LG4A is the six-stage fourth-order construction in Casas and Iserles,
Appendix A.1. Its final correction is the full commutator
`-(1/6)*[Q1,Q2-Q3+Q5+Q6/2]`. Both products must use the complete second
operand. For Hermitian Hamiltonians, the stage algebra elements and this
commutator are skew Hermitian, so the exponent preserves the unitary
structure. An unmatched product generally loses that property even when
all sampled generators commute.

The conversion `prop_scale=1i/dt` accounts for the `exp(-1i*L*dt)` convention
of `step`; it applies the intended algebra exponential without another
sign or time factor. In a Hilbert density-matrix formalism, `step` applies
the corresponding two-sided unitary conjugation. The registered
`kernel/dynamic_iserstep_highorder` regression includes exact commuting and
rotating-field limits, nonlinear order refinement, and density invariants.
