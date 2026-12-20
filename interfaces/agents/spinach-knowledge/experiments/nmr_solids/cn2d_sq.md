# experiments/nmr_solids/cn2d_sq.m

[Canonical MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/nmr_solids/cn2d_sq.m) · [Spinach Wiki](https://spindynamics.org/wiki/index.php?title=cn2d_sq.m)

## Experiment and coherence pathway

This function implements the single-quantum version of the 13C-detected 14N-13C MAS two-dimensional correlation experiment described by Jarvis, Haies, Williamson, and Carravetta ([DOI: 10.1039/c3cp50787d](https://doi.org/10.1039/c3cp50787d)). It takes `parameters.rho0` as the initial state and `parameters.coil` as the detection state.

`parameters.spins` is a two-entry cell array with 14N first and the refocused partner second. The code obtains `L+` operators for these nuclei, forms their x/y components, and embeds the operators in the Fokker-Planck spatial dimension with `kron(speye(parameters.spc_dim),...)`. It evolves the initial state under 14N RF at `rf_pwr` for `rf_dur`: the cosine component uses the 14N x operator and the sine component uses the y operator. It then selects partner single-quantum coherence (`-1` or `+1`) and 14N single-quantum coherence (`-1` or `+1`).
For indirect sample `j` (zero-based), the partner receives an ideal x-π pulse between two equal delays of `j/(2*sweep(1))` seconds under `H+1i*R+1i*K`. Both branches then receive a finite 14N x pulse at `rf_pwr` for `rf_dur` to reconvert coherence before detection with `parameters.coil`.

The source labels this a MAS experiment, while its explicit spatial field is `spc_dim`; it does not accept a rotor rate or field orientation as a sequence parameter. The supplied `H`, `R`, `K`, and `spin_system` carry the modeled dynamics. The function body defines finite-duration 14N RF evolution, coherence selection, partner refocusing, and detection.

## Inputs and units

Call signature: `fid=cn2d_sq(spin_system,parameters,H,R,K)`.

- `parameters.spins`: `{'14N','13C'}` in the paper or `{'14N','1H'}` in the shipped MAS examples.
- `parameters.spc_dim`: Fokker-Planck spatial dimension used to lift spin operators.
- `parameters.sweep`: two sweep widths in Hz.
- `parameters.npoints`: numbers of points in the two dimensions.
- `parameters.rho0`: initial state.
- `parameters.coil`: detection state.
- `parameters.rf_pwr`: 14N RF power in Hz.
- `parameters.rf_dur`: 14N RF pulse duration in seconds.
- `H`, `R`, `K`: compatible square Hamiltonian, relaxation, and kinetics matrices supplied by the context function.

The consistency checks require `sphten-liouv` formalism, matching matrix dimensions, and two entries each for the spin list, sweep widths, and point counts; RF power and pulse duration are positive real scalars.

## Output

`fid.sin` and `fid.cos` are the sine and cosine States components, each with `npoints(2)` direct-time rows and `npoints(1)` indirect-time columns. Both axes start at zero and span `npoints(i)-1` sampling intervals of `1/sweep(i)` seconds. The indirect trajectory and refocusing each use half the indirect sampling interval as their propagation step.
