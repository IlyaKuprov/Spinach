# kernel/utilities/rlx_scalar.m

## Purpose

Computes the scalar relaxation superoperator using Redfield theory, from a background Hamiltonian, a stochastically modulated interaction operator, and a multi-exponential correlation function specified as weights and correlation times. Source: [Spinach GitHub](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/rlx_scalar.m).

## Behaviour

- Syntax: `R=rlx_scalar(spin_system,H0,H1,tau_c_array)`.
Supply Liouville-space commutation superoperators, not Hilbert-space Hamiltonians. The routine does not construct commutators. Include any non-zero time or ensemble mean of the fluctuating interaction in `H0` and use only the fluctuations in `H1`.

The Redfield integral is a weighted sum over non-zero correlation times and weights. For each time `tau_c`, the auxiliary matrix exponential method integrates up to `2*tau_c*log(1/spin_system.tols.rlx_integration)`. Modes annihilated by `H1` need not decay; for example, pure dephasing leaves populations unchanged.

## Inputs and outputs

Inputs:

- `spin_system` — Spinach spin system object supplying tolerances (`spin_system.tols.rlx_integration`) and cleanup parameters.
- `H0` — background Hamiltonian commutation superoperator in rad/s, a Hermitian square matrix.
- `H1` — commutation superoperator of the fluctuating interaction including its root mean square modulation depth, in rad/s; Hermitian square matrix of the same dimension as `H0`.
- `tau_c_array` — cell array of real two-element vectors of the form `{[weight_a,tau_a],[weight_b,tau_b],...}`, giving weights of the exponential components of the correlation function and the associated correlation times (e.g. `{[1.0,1e-12]}`); correlation times must be non-negative and in seconds.

Output:

- `R` — relaxation superoperator, in inverse seconds, possibly with null modes.

## References

- Source file: [kernel/utilities/rlx_scalar.m on GitHub](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/rlx_scalar.m)
- Spin Dynamics Wiki page for the function: [rlx_scalar.m](https://spindynamics.org/wiki/index.php?title=rlx_scalar.m)
