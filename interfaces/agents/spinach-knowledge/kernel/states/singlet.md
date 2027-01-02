# kernel/states/singlet.m

- Signature: `S=singlet(spin_system,spin_a,spin_b)`

## Purpose

Constructs the singlet projector for two distinct spin-1/2 particles. The spin indices must be distinct positive integers within the spin system, and both selected spins must have multiplicity 2 and belong to the same substance.

## Construction

The function obtains pair operators from `state` in the caller's `spin_a,spin_b` order, then forms

`S=EE-4*(XX+YY+ZZ)`

where `EE`, `XX`, `YY`, and `ZZ` are the identity, x-, y-, and z-operator products on that pair. Each bare pair projector has unit trace. The physical density is `c*kron(P,eye(d)/d)` up to spin order, where `P` is the pair projector, `c` is the host concentration, and `d` is the spectator dimension. Its trace is `c`; all other blocks vanish. For detection, form the bare projector with `coil_state` and spectator identities; omit the factor of four that converts a prepared pair to full population.

Liouville vectors represent concentration-weighted operators, not wavefunctions. In `sphten-liouv` only components present in the chosen basis survive. The complete singlet requires the identity and all contributing two-spin tensor components. If only single-spin terms and the identity are available, only `EE` remains.

## Output

- `S` is a density matrix in Hilbert-space formalism or a state vector in Liouville-space formalism.

- Source: https://github.com/IlyaKuprov/Spinach/blob/main/kernel/states/singlet.m
- Wiki: https://spindynamics.org/wiki/index.php?title=singlet.m
- Related: [state](../state.md)
