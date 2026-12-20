# experiments/nmr_liquids/ct_hsqc.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/nmr_liquids/ct_hsqc.m) · [Spinach Wiki: ct_hsqc.m](https://spindynamics.org/wiki/index.php?title=ct_hsqc.m)

- Signature: `fid=ct_hsqc(spin_system,parameters,H,R,K)`

## Purpose

Constant-time phase-sensitive HSQC, citing [DOI 10.1016/0022-2364(92)90144-V](https://doi.org/10.1016/0022-2364(92)90144-V) and [DOI 10.1007/BF00227470](https://doi.org/10.1007/BF00227470). The source describes a two-channel liquid-NMR sequence, not an imaging or flow experiment.

## Inputs

- `parameters.sweep`: two positive sweep widths in Hz, ordered [F1, F2].
- `parameters.npoints`: two point counts, ordered [F1, F2].
- `parameters.spins`: two different isotope names in a cell array, ordered {F1, F2}; the header's example is `{'13C','1H'}`.
- `parameters.J`: nonzero working scalar coupling in Hz. The source uses `abs(1/(4*parameters.J))` for its J-evolution interval.
- `parameters.decouple_f2`: optional cell array of isotope names to decouple in F2; if omitted, the source sets it to an empty cell array. The source header gives `{'15N','13C'}` as an example.
- `parameters.rho0`: optional single initial state column, default `Lz` on F2.
- `parameters.coil`: optional single detection state column, default `L+` on F2.
- `H`, `R`, and `K`: Hamiltonian, relaxation, and kinetics matrices supplied by the context function; the source combines them as `H + 1i*R + 1i*K`. The implementation requires the `sphten-liouv` formalism.

## Sequence, phase selection, and detection

Pulses act on all spins matching the F1 (`Cx`) or F2 (`Hx`, `Hy`) isotope channel. A 90-degree x pulse on F2 precedes two J intervals separated by simultaneous inversion on both channels. A 90-degree y pulse on F2 and the difference of positive and negative 90-degree x rotations on F1 establish the phase-sensitive pathway.

The F1 grid runs from zero to `CT=(parameters.npoints(1)-1)/parameters.sweep(1)` seconds in steps of `1/parameters.sweep(1)`. The delays `(CT-t1)/2`, `CT/2`, and `t1/2` sum to CT, with a pi pulse on F1 after the first delay and on F2 after the second.

The two pathways select coherence order zero on F2 and +1 or -1 on F1. After further pulses and J evolution, the sequence decouples the requested isotopes and acquires the signal at intervals of `1/parameters.sweep(2)` seconds. For natural-abundance simulations, use `dilute.m` to generate isotopomers and run CT-HSQC separately for each, as in `ct_hsqc_sucrose.m`.

## Output and scope

- `fid.pos` and `fid.neg`: States quadrature components, each with `parameters.npoints(2)` direct (F2) rows and `parameters.npoints(1)` indirect (F1) columns.

This documents the parameterised pulse sequence; it does not report measured data or assert that a simulation was executed or validated.
