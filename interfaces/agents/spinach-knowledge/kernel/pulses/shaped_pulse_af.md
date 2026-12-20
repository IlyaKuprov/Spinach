# kernel/pulses/shaped_pulse_af.m

- MATLAB source: [kernel/pulses/shaped_pulse_af.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/pulses/shaped_pulse_af.m)
- Spinach wiki: [shaped_pulse_af.m](https://spindynamics.org/wiki/index.php?title=shaped_pulse_af.m)
- Signature: `[rho,traj,P]=shaped_pulse_af(spin_system,L0,Lx,Ly,rho,rf_frq_list,rf_amp_list,rf_dur_list,rf_phi,max_rank,method)`
- Reference: [Eq. 33](http://dx.doi.org/10.1016/j.jmr.2016.07.005)

## Purpose

Propagates a shaped RF pulse in amplitude-frequency coordinates using the Fokker–Planck formalism in Eq. 33 of the cited paper.

## Construction and propagation

The source sets the phase-coordinate dimension to `2*max_rank+1`, obtains phase coordinates and a derivative operator with `fourdif`, and adds `rf_phi` to the phase coordinates. It builds the background term from `L0`, the phase-dependent RF term from `cos(phases)*Lx + sin(phases)*Ly`, and the phase-turning generator from the derivative operator. For slice `n`, the generator passed to the propagator is `F0 + rf_amp_list(n)*F1 + 2i*pi*rf_frq_list(n)*M`, applied for `rf_dur_list(n)`.

The frequency, amplitude, and duration lists describe successive piecewise-constant slices and must have equal lengths. Their time discretisation must also be sufficiently fine to reproduce the intended waveform; check convergence as the slices are refined, independently of `max_rank` convergence. This implementation does not apply a separate temporal window or filter. Its supported formalisms are state-vector based: `sphten-liouv`, `zeeman-liouv`, or `zeeman-wavef`.

## Inputs and outputs

- `L0` — background drift Liouvillian; `Lx` and `Ly` — X and Y projections of the RF operator.
- `rho` — initial state vector or horizontal stack of state vectors.
- `rf_frq_list` — RF frequencies in Hz, relative to the offsets and/or rotating frames used to construct `L0`.
- `rf_amp_list` — RF amplitudes in radians per second; `rf_dur_list` — slice durations in seconds.
- `rf_phi` — phase of the first pulse slice, added to the phase coordinates.
- `max_rank` — finite positive integer truncation rank. Increase it until the result stops changing; the source describes 2 as a starting point, not a guaranteed converged setting.
- `method` — `'expv'` (Krylov propagation), `'expm'` (explicit exponential propagation), or `'evolution'` (Spinach evolution function).
- `rho` — propagated state; optional `traj` — a `1 x (nsteps+1)` cell array including the initial state; optional `P` — effective pulse propagator, available with `method='expm'` and described by the source as expensive.

A positive frequency `f` in Hz rotates the RF axis towards decreasing phase: `dphi/dt=-2*pi*f`. To match the Cartesian waveform from `chirp_pulse` at slice boundaries, use its initial phase for `rf_phi` and negate its mean frequency over each slice. Using the opposite sign can move excitation far from the intended offset.

## Implicit phase differentiation

Enabling `sys.enable={'polyadic'}` uses `fourdif` for the phase derivative in the `expv` and `evolution` methods. The phase grid, RF frequency sign, rotor rank, state-stack projection, and waveform slices are unchanged. The multiplier is constructed once and uploaded with the other generators before GPU propagation. The `expm` method retains an explicit phase derivative and materialises its generators so that the effective propagator remains available.

The supplied `L0`, `Lx`, and `Ly` must also be materialisable for `expm`. In particular, a Fourier-flow background built with polyadics enabled contains action-only FFT cores and is rejected during materialisation. Build that background with polyadics disabled when an explicit pulse propagator is required; changing the option only at the pulse call does not convert an already constructed implicit background. Use `expv` or `evolution` for an action-only background when only state propagation is needed.
