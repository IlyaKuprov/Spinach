# kernel/summaries/summary_basis_opts.m

Source: [kernel/summaries/summary_basis_opts.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/summaries/summary_basis_opts.m) · [Spinach Wiki](https://spindynamics.org/wiki/index.php?title=summary_basis_opts.m)

- Signature: `summary_basis_opts(spin_system)`

## Purpose

Reports the selected basis formalism. Only for the `sphten-liouv` formalism, it also reports the configured approximation and its associated levels, graph settings, and cutoffs.

## Reported settings

Formalism labels are: `zeeman-wavef` (Zeeman wavefunction), `zeeman-hilb` (Zeeman Hilbert-space matrix), `zeeman-liouv` (Zeeman Liouville-space matrix), and `sphten-liouv` (spherical-tensor Liouville-space).

For `sphten-liouv`, the approximation report is selected by `spin_system.bas.approximation`:

- `IK-0`: reports `inter_level`, described as correlations of all spins up to that order within each chemical substance.
- `IK-1`: connected groups of up to `inter_level` spins on the coupling graph and up to `prox_level` spins on the proximity graph.
- `IK-2`: each spin and its nearest neighbours on the coupling graph, with the same proximity rule as `IK-1`.
- `IK-DNP`: the three entries of `inter_level` give maximum inter-electron, electron-nuclear, and inter-nuclear correlation levels, with nearest neighbours on the coupling graph.
- `IK-SBS`: the three entries of `inter_level` give maximum boson-boson, spin-boson, and spin-spin correlation levels. For mode edges the same strict cutoff applies to absolute scalar channel strengths, the selected tensor measure for coupling derivatives, and the 2-norm for Zeeman derivatives.
- `none`: reports that the starting basis is complete on all spins.

A chain suffices for connectivity: each proximity edge must be shorter than `prox_cutoff`, but the endpoints of the chain need not be. For a spin-pair tensor `J` in Hz, `basis` requires the selected measure to be strictly greater than `inter_cutoff` in Hz. For `IK-1`, `IK-2`, and `IK-SBS` the measure is `abs(trace(J)/3)` for `scalar_couplings` and `norm(J,2)` otherwise. `IK-DNP` always uses `norm(J,2)`.

The code prints configured values; it does not calculate or validate the physical meaning of the selected approximation. Proximity is printed in Angstrom and the interaction cutoff in Hz. Correlation levels are dimensionless integers.

## Parameters / inputs

- `spin_system` - Spinach spin system structure.

## Output and side effects

Writes the selected formalism and, when applicable, approximation details through `report.m` to the console or configured output. It checks that `spin_system` is a structure and otherwise does not modify it. Unknown formalism or approximation values raise an error.
