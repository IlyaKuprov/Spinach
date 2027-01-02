# kernel/utilities/sphten2zeeman.m

**Source:** [https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/sphten2zeeman.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/sphten2zeeman.m)

## Purpose

Returns a projector matrix `P` that converts state vectors written in the spherical tensor basis set used by Spinach into state vectors written in the Zeeman basis set in Liouville space, via `rho_zeeman = P * rho_sphten`. The reciprocal Hilbert dimension of each substance is included in `P`, so that `state`, `unit_state`, and `equilibrium` convert without further scaling.

## Behaviour

- The function first calls an internal consistency check (`grumble`) that errors with `'this function is only available for sphten-liouv formalism.'` unless `spin_system.bas.formalism` is `'sphten-liouv'`.
- Each substance is converted independently from `bas.basis{n}`, using the multiplicities of `chem.parts{n}`. The resulting sparse matrices are assembled as a direct sum: no inter-substance coherences are introduced.
- Each local tensor product is divided by its Frobenius norm and by `sqrt(D_n)`, where `D_n` is the local Hilbert dimension. The unit column of `P` is `vec(I_D_n)/D_n`, because the source unit coordinate of a density is its physical trace.
- The matrix converts densities. Use `coil_state` in a Zeeman formalism to obtain observables; `P*coil_sphten` is smaller by `D_n` in each block.
- The projector need not be square and may be huge.

## Inputs and outputs

**Inputs**

- `spin_system` — main Spinach data structure using the `sphten-liouv` formalism and including basis set information.

**Outputs**

- `P` — basis transformation for state vectors, `rho_zeeman=P*rho_sphten`.

## References

- Spinach Wiki: [sphten2zeeman.m](https://spindynamics.org/wiki/index.php?title=sphten2zeeman.m)
