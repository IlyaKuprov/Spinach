# interfaces/gaussian/gparse.m

[Canonical MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/interfaces/gaussian/gparse.m) · [Spinach Wiki: gparse.m](https://spindynamics.org/wiki/index.php?title=gparse.m)

- Signature: `props=gparse(filename,options)`

## Input and options

`filename` must be a nonempty character vector naming an existing Gaussian 03, 09, or 16 output log. The optional `options` argument is a cell array of character vectors; valid entries are `'g_nosymm'`, `'cst_nosymm'`, and `'hfc_nosymm'`. By default, parsed g, chemical-shielding, and hyperfine tensors are symmetrised; each corresponding option disables that symmetrisation. Other entries and non-cell/non-character options are rejected.

The parser reads the existing text log using MATLAB file and text-processing functions; it does not launch Gaussian. The source recommends a route section containing `#p nmr=(giao,spinspin,susceptibility) output=pickett pop=minimal IOp(6/82=1)` to produce a useful property log. This is guidance, not an argument checked by the parser.

## Returned property structure

The single output is a structure, not a Spinach system. Parsed fields include input and standard geometries in Å, atom count, method, SCF energy in Hartree, atomic numbers and symbols, charge, multiplicity, spin components and `s_sq`, and isotope mass numbers, atomic masses, nuclear spins, quadrupole moments, and magnetic moments when present. `mass_numbers` records mass information from the `#p` isotope table, the atom masses of a vibrational analysis (which reflect `Freq=ReadIsotopes`), and `Iso=` labels in the molecule specification echo. An unlabelled atom in that echo has mass number `NaN`; the field may be absent when there is no mass information or specification echo. A new molecule specification resets these mass records. Special geometry symbols include `Bq` for ghost atoms, `X` for dummy atoms, and `TV` for translation vectors. The last job printing coordinates determines `std_geom`. Its standard orientation takes precedence; otherwise its input or Z-Matrix orientation supplies the frame, so a NoSymm shielding tensor is not paired with an earlier job’s standard coordinates. A job without a coordinate table leaves the frame unchanged.

`props.isotopes` is a separate cell array of isotope strings in geometry order, with empty entries for ghosts, dummies, and translation vectors. For a real atom, a label in a hyperfine table takes precedence. Otherwise the parser uses the stated mass isotope, from the mass tables or from a quadrupole table label, if it has nonzero spin, then Gaussian's default for that element's magnetic properties. A quadrupole table label is a mass isotope: a carbon printed as `C(12)` there remains `13C`. Examples of those defaults are `1H`, `13C`, `14N`, `17O`, `19F`, `29Si`, `31P`, `33S`, and `35Cl`. Gaussian supplies no magnetic selenium default: the fallback is spin-zero `80Se`. Inspect `sys.isotopes` after import rather than assuming that a particular log used these defaults.

Magnetic-property fields are conditional on the printed sections: `hfc.iso` and `hfc.full.matrix` are hyperfine values/tensors in Gauss; `g_tensor.matrix` and its eigenvalues/eigenvectors describe the dimensionless g tensor; `cst` contains absolute shielding tensors; `k_couplings` and `j_couplings` are isotropic couplings in Hz; `srt` contains spin-rotation tensors in Hz; and `nqi` contains traceless nuclear quadrupolar tensors in Hz for the isotope that Gaussian prints beside each tensor. `gparse` does not return `props.efg`. Other parsed values include susceptibility, Gibbs free energy in Hartree, and electric dipole moment in Debye. `filename`, `error`, and `complete` identify the source log and termination state.

## Transformations and checks

For Link1/multi-job logs, the parser processes the occurrences in the text and retains the latest occurrence of each parsed property rather than returning one structure per job. It reads geometries and the Gaussian isotope table, and constructs atomic symbols from the atomic numbers. The anisotropic spin-dipole part of the HFC is normalised by `multiplicity-1` before it is combined with the isotropic Fermi-contact term; closed-shell HFC sections are ignored. If an anisotropic HFC section appears without multiplicity, parsing stops with an error.

The parser checks the HFC unit columns using the factor `2.802495`. When it recognises the printed g-shift heading, it compares the eigenvalues of the symmetric part of the g tensor with `2.0023193043 + 1e-6 * shift_ppm` (absolute tolerance `1e-6`). With `'g_nosymm'`, the returned eigensystem is that of the original tensor and may have complex eigenvalues.

A finite discrepancy greater than `1e-3` ppm between the shielding trace divided by three and the printed isotropic shielding raises an error. Gaussian overflow asterisks become `NaN`, which can defeat this check. Verify that the tensor entries and printed isotropic values are finite.

Both flags start at zero. A line beginning with `Error termination` or `Erroneous write.` sets `props.error` to one. `Normal termination` sets `props.complete` to one and `Entering Gaussian System` resets it to zero. An interrupted log may leave both flags at zero, producing a warning. These flags describe the log as a whole: check normal termination and the requested properties for each job separately.

[Spinach Wiki: gparse.m](https://spindynamics.org/wiki/index.php?title=gparse.m)
