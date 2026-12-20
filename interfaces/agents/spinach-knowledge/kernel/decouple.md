# kernel/decouple.m

Source: [kernel/decouple.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/decouple.m) · [Spinach Wiki](https://spindynamics.org/wiki/index.php?title=decouple.m)

- Signature: `[L,rho]=decouple(spin_system,L,rho,spins)`

## Purpose

The returned generator removes interactions involving the selected spins, modelling ideal decoupling rather than simulating pulses. The returned state retains only the identity component on those spins. After a state-only call, the original generator can immediately regenerate selected-spin terms.

## Spin-system context

`spin_system=create(sys,inter)` must be followed by `spin_system=basis(spin_system,bas)` for nonempty selections (see [basis](basis.md)). An empty selection returns before any basis access. `decouple` reads its formalism, basis, isotope labels, spin multiplicities/count, and Liouvillian cleanup tolerance; it does not assemble or recreate the spin system. See the sibling [create.m page](create.md).

## Inputs and outputs

- `spin_system`: the Spinach spin-system structure with its basis set for nonempty selections. The supported formalisms are `sphten-liouv`, `zeeman-liouv`, and `zeeman-hilb`; Fokker–Planck direct products are supported in the Liouville-space formalisms.
- `L`: a square Liouvillian, or a Hamiltonian in `zeeman-hilb`; it may be empty. When both nonempty `L` and `rho` are supplied, the code requires the column count of `L` to equal the row count of `rho`.
- `rho`: a state vector or a stack of state vectors in Liouville space; in `zeeman-hilb`, a density matrix or a stack of density matrices. It may be empty. The spin-space basis size is taken from `spin_system.bas.offsets(end)`; the routine treats additional Fokker–Planck coordinates as a direct-product factor.
- `spins`: selected spins as a cell array of isotope names (for example, `{'13C','1H'}`) or numeric spin indices (for example, `[1 2]`). An empty selection returns immediately.
- Outputs `L` and `rho` are modified only when requested as outputs and their corresponding inputs are nonempty.

## Projection performed

In `sphten-liouv`, the zero mask flags rows with nonzero selected-spin entries in each local descriptor. Global spin selections are mapped through `chem.parts{n}`, and the masks are placed at the block offsets. Those state components are zeroed in `rho`, and the matching rows and columns of `L` are zeroed. With a Fokker–Planck direct product, this mask is repeated across the spatial/orientational subspace. For polyadic Liouvillians, the same zero mask is applied as a diagonal projector on both sides, preserving unopened implicit cores rather than requiring indexed assignment.

In the Zeeman formalisms, spin involvement is not diagonal in the Zeeman basis. The code instead constructs a projector onto the selected spins' identity components, using the spin multiplicities and matrix-unit factors. For `zeeman-liouv`, the projector is extended over any Fokker–Planck coordinates; it is applied to both sides of `L` and to `rho`. For `zeeman-hilb`, the Hamiltonian and density-matrix stack are reshaped into Liouville-space columns, projected, and reshaped back. Thus each selected-spin Hamiltonian/state factor is reduced to its identity-component average, as described in the source comments.

After a requested nonempty `L` is projected, the routine calls `clean_up` with `spin_system.tols.liouv_zero`.

## Guards

The source rejects unsupported formalisms, nonsquare `L`, incompatible nonempty `L`/`rho` dimensions, unknown isotope labels, and numeric spin indices that are non-real, below 1, nonintegral, or above the system spin count. The call may omit either data argument by passing it empty.

Multi-substance Zeeman filtering is unsupported and raises `Spinach:decouple:segmentedZeeman` before constructing a tensor-product channel or applying a diagonal mask. Single-substance Zeeman and segmented spherical-tensor paths remain available.
