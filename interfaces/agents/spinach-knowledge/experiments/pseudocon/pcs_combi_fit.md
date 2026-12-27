# experiments/pseudocon/pcs_combi_fit.m

Source: [MATLAB implementation](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/pseudocon/pcs_combi_fit.m) · [Spinach Wiki](https://spindynamics.org/wiki/index.php?title=pcs_combi_fit.m)

## Purpose

Searches ambiguous diamagnetic and paramagnetic shift assignments, scoring each pairing by how well a fitted susceptibility tensor explains the resulting pseudocontact shifts. The routine performs assignment enumeration and PCS fitting; it is not a pulse-sequence simulation.

## Inputs

The input is a `parameters` structure with these fields:

- `hfcs`: cell array of 3-by-3 hyperfine tensors in Gauss, typically from `gparse`.
- `isotopes`: cell array of isotope-name character strings in group order, then in index order within each group, one label per spin, for example {'1H','1H'}.
- `spin_groups`: cell array of nonempty integer index vectors, one per shift pair, listing its indices into `hfcs`; the source gives `{[28 22 30]; [25 33 81]}` as an example.
- `d_shifts` and `p_shifts`: vectors of diamagnetic and paramagnetic chemical shifts, respectively, in ppm, with one entry per spin group. Different groups may have equal shifts.
- `d_ambig` and `p_ambig`: cell arrays of integer index groups marking shift entries whose diamagnetic or paramagnetic assignment may be permuted. These indices rearrange the corresponding shift vectors.

Use a nonempty cell vector of nonempty row vectors on each side. An index may occur only once per side, independently of its shift value. Omitted positions stay fixed; use `{1}` to fix every position.

The source checks required fields and rejects an obsolete `nel` field because hyperfine tensors are normalised per unpaired electron. Only the hyperfine tensors and shifts are expanded over the groups. The isotope labels are passed unchanged with these arrays to `pcs2chi`, which checks their compatible lengths and tensor/isotope types.

## Assignment search and outputs

For each ambiguity group, `perms` enumerates the possible orderings; the routine forms the Cartesian product of these permutations independently for the diamagnetic and paramagnetic shifts. For every pair of complete assignments, it subtracts the diamagnetic shift vector from the paramagnetic vector. The per-group PCS values are expanded over `spin_groups`, pairing each spin's `hfcs` and isotope, and passed to `pcs2chi`. The assignment score is the `pcs2chi` least-squares error; the minimum-scoring pair is selected. Candidate scoring uses `parfor`.

The selected per-group shifts are returned as `d_shifts` and `p_shifts`. The routine then returns per-spin predicted PCS values from `hfc2pcs`, selected per-spin experimental PCS values (paramagnetic minus diamagnetic), and fitted susceptibility `chi`. `total_theo` adds predicted PCS values to the selected diamagnetic shifts repeated according to the number of spins in each `spin_groups` entry.

The underlying PCS tensor fit uses the model cited by `pcs2chi`: [DOI 10.1039/C4CP03106G](https://doi.org/10.1039/C4CP03106G).