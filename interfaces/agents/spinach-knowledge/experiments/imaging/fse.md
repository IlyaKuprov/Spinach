# experiments/imaging/fse.m

- Signature: `mri=fse(spin_system,parameters,H,R,K,G,F)`.
- Canonical implementation: `experiments/imaging/fse.m` — https://github.com/IlyaKuprov/Spinach/blob/main/experiments/imaging/fse.m.

## Contract and sequence

Call from `imaging()`, which supplies `H`, `R`, `K`, `G`, and `F`. The background generator is `B=H+F+1i*R+1i*K`. The first spin named in `parameters.spins` defines the transverse pulse operator. The code applies a 90-degree pulse about `Ly`, evolves under `B` alone for `pe_grad_dur`, moves to the left edge of readout k-space with `G{2}`, and for each phase-encode row applies a 180-degree pulse, encodes with `G{1}`, samples the readout trajectory under `G{2}` through the coil state, then rewinds the phase gradient. In this implementation there is one 180-degree refocusing pulse and one readout per phase-encode row; it reconstructs after acquiring the rows.

The initial delay balances the first phase-encoding interval without adding gradient area. The excitation-to-inversion and inversion-to-readout-centre intervals are both `pe_grad_dur+ro_grad_dur/2`. Subsequent rewinders supply the balancing interval for the next inversion.

Supply full vectors to `imaging()` or, independently for each missing vector, supply matching cell arrays of spatial phantoms and spin states: `rho0_ph` and `rho0_st` for preparation, `coil_ph` and `coil_st` for detection. The context sums `kron(phantom(:),state)` over each set of pairs. This is an MRI sequence, not a DNP preparation or polarisation measurement; no measured signal magnitude is reported.

## Parameters and units

- `parameters.rho0`: input state vector; `parameters.coil`: detection state vector. Both must match the dimension of `H`.
- `parameters.spins`: nonempty cell array of character strings; `parameters.spins{1}` selects the pulse channel, not the detector.
- `parameters.npts`: vector of positive integer spatial sample counts; `parameters.image_size`: two odd integer counts, each at least three, [phase rows, readout points]; the `imaging()` context rejects even sizes.
- `parameters.pe_grad_amp`, `parameters.ro_grad_amp`: real scalar phase/readout gradient amplitudes in T/m along `G{1}` and `G{2}`.
- `parameters.pe_grad_dur`, `parameters.ro_grad_dur`: corresponding gradient durations in seconds.
- `G` must contain at least two operators. `H`, `R`, `K`, and `F` are same-size matrices. The source accepts `sphten-liouv` and `zeeman-liouv` formalisms.

## Returned image and source-derived numerical facts

The sampled complex array has dimensions `image_size(1)-by-image_size(2)`, with phase rows first and readout samples second. The source spaces phase amplitudes with `linspace(-pe_grad_amp,+pe_grad_amp,image_size(1))`; readout spacing is `ro_grad_dur/(image_size(2)-1)` seconds. The y refocusing pulses reverse the excited x magnetisation on odd echoes. FSE negates odd rows before square-sinebell apodisation and centres both Fourier axes with `real(fftshift(fft2(ifftshift(fid))))`. For example, the minimum accepted `image_size` of `3-by-3` produces a 3-by-3 sampled array and reconstructed matrix; this illustrates dimensions only, not an image result. The gradient spacing above is the source-defined timing formula.

## References

- [Spinach documentation: `fse.m`](https://spindynamics.org/wiki/index.php?title=fse.m).
- [Canonical MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/imaging/fse.m).
