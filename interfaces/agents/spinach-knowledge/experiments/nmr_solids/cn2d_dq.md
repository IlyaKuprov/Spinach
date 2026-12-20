# experiments/nmr_solids/cn2d_dq.m

[Canonical MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/nmr_solids/cn2d_dq.m) · [Spinach Wiki](https://spindynamics.org/wiki/index.php?title=cn2d_dq.m)

## Experiment and coherence pathway

This function implements the double-quantum version of a 13C-detected 14N-13C MAS two-dimensional correlation experiment described by Jarvis, Haies, Williamson, and Carravetta ([DOI: 10.1039/c3cp50787d](https://doi.org/10.1039/c3cp50787d)). It accepts the initial state and detection state as `parameters.rho0` and `parameters.coil`; it does not generate those states itself.

`parameters.spins` is a two-entry cell array with 14N first and the refocused partner second. The routine obtains `L+` operators for those nuclei, converts them to x/y operators, and embeds them in the Fokker-Planck spatial dimension using `kron(speye(parameters.spc_dim),...)`. Preparation applies a finite 14N RF evolution of duration `rf_dur` at `rf_pwr`: the cosine component uses `Nx`, and the sine component uses `(Nx+Ny)/sqrt(2)`. The routine then selects partner single-quantum coherence (`-1` or `+1`) together with 14N double-quantum coherence (`-2` or `+2`).
For indirect sample `j` (zero-based), the partner receives an ideal x-π pulse between two equal delays of `j/(2*sweep(1))` seconds under `H+1i*R+1i*K`. Both branches then receive a finite 14N x pulse at `rf_pwr` for `rf_dur` to reconvert coherence before detection with `parameters.coil`.

The source describes this as a MAS experiment, but this function's explicit spatial control is `spc_dim`; it has no sequence parameter for a rotor rate or field orientation. `H`, `R`, `K`, and `spin_system` are supplied by the context, so any modeled orientation or MAS dependence must be represented there. The function itself does not define a DANTE pulse train, REDOR rotor-synchronised recoupling block, overtone-CP step, or pseudocontact-tensor calculation; those interpretations are not supported by this mapped source.

## Inputs and units

Call signature: `fid=cn2d_dq(spin_system,parameters,H,R,K)`.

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
