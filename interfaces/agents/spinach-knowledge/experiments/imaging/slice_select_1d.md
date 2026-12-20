# experiments/imaging/slice_select_1d.m

Source: [MATLAB on GitHub](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/imaging/slice_select_1d.m) · [Spin Dynamics Wiki](https://spindynamics.org/wiki/index.php?title=slice_select_1d.m)

- Signature: `fid=slice_select_1d(spin_system,parameters,H,R,K,G,F)`

## Purpose and inputs

This parameterised sequence applies a shaped slice-selective pulse to the supplied 1D phantom state, rephases it, then uses `basic_1d_hard` for spin echo readout with hard 90° y and 180° x pulses. It is called from `imaging()` with `H`, `R`, `K`, `G`, and `F`; the sequence receives numeric initial and detection states (`parameters.rho0` and `parameters.coil`). Supply each directly or have `imaging()` assemble it from paired cells (`rho0_ph` and `rho0_st`, or `coil_ph` and `coil_st`). The sequence requires `parameters.ss_grad_amp` (slice-gradient amplitude in T/m), and shaped-pulse settings `parameters.rf_frq_list` (Hz relative to the offset frame of H), `parameters.rf_amp_list` (rad/s), `parameters.rf_dur_list` (seconds), `parameters.rf_phi` (pulse phase at time zero in radians), and `parameters.max_rank` (maximum Fokker–Planck pulse-operator rank; 2 is usually enough). `parameters.spins{1}` identifies the selected spin; `parameters.npts` defines the spatial grid over which the pulse acts. The called hard-readout helper also uses `parameters.ro_grad_amp` (readout-gradient amplitude, T/m), `parameters.sweep` (Hz), and `parameters.npoints` (acquired FID point count). The imaging context applies `parameters.offset` (Hz) to H before slice selection, not at readout.

The sequence uses `L=H+F+1i*R+1i*K` and the source restricts it to `sphten-liouv` formalism. It constructs `Lx` and `Ly` over the `prod(parameters.npts)` spatial locations, applies the shaped RF pulse specified in amplitude-frequency coordinates (fixed or swept frequency) with `L+parameters.ss_grad_amp*G{1}`, and rephases with the minus-gradient Liouvillian for half the sum of the RF-pulse durations. It acts on the caller-supplied `parameters.rho0`.

## Returned signal and axis interpretation

The function returns only `fid`, the k-space/free-induction signal produced by `basic_1d_hard`; Fourier transformation yields the image. The acquired signal length is controlled by `parameters.npoints`, while the phantom spatial discretisation is `parameters.npts`; this function does not return a separate coordinate-axis vector. This is a parameterised design, not a measured or run-verified image. No numeric worked example or DOI is present in the source or existing page; the source's rank-2 guidance is retained above.
