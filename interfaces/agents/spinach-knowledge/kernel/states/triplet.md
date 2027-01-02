# kernel/states/triplet.m

- Signature: `[TU,T0,TD]=triplet(spin_system,spin_a,spin_b)`

## Purpose

Constructs the three triplet projectors for two distinct spin-1/2 particles. The spin indices must be distinct positive integers within the spin system, and both selected spins must have multiplicity 2 and belong to the same substance. The outputs are projectors, not kets, so `zeeman-wavef` is rejected. Pair operators are built in the caller's `spin_a,spin_b` order.

## Construction and normalisation

The function obtains identity, single-spin z, and pairwise Cartesian operators from `state`, then forms

- `TU=EE+2*(ZE+EZ)+4*ZZ` (up projection)
- `T0=EE+4*(XX+YY-ZZ)` (middle projection)
- `TD=EE-2*(ZE+EZ)+4*ZZ` (down projection)

Each bare pair projector has unit trace. The physical density is `c*kron(P,eye(d)/d)` up to spin order, where `P` is the pair projector, `c` is the host concentration, and `d` is the spectator dimension. Its trace is `c`; all other blocks vanish. For detection, form the bare projector with `coil_state` and spectator identities; omit the factor of four that converts a prepared pair to full population.

Liouville vectors represent concentration-weighted operators, not wavefunctions. In `sphten-liouv` only components present in the chosen basis survive.

## Outputs

- `TU`, `T0`, and `TD` are returned in that order: up, middle, and down. Each is a density matrix in Hilbert-space formalism or a state vector in Liouville-space formalism.

- Source: https://github.com/IlyaKuprov/Spinach/blob/main/kernel/states/triplet.m
- Wiki: https://spindynamics.org/wiki/index.php?title=triplet.m
- Related: [state](../state.md)
