# experiments/slowpass.m

- MATLAB source: [experiments/slowpass.m](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/slowpass.m)
- Signature: `spectrum=slowpass(spin_system,parameters,H,R,K)`

## What the routine computes

`slowpass` evaluates the response at specified frequency points directly from the Liouvillian resolvent; it does not first calculate a complete FID and Fourier-transform it. In the default `parameters.mode='linear'`, the source is the supplied initial state. Saturated mode instead uses a thermal source, independent of any supplied initial state.

The routine moves the inputs to the adjoint representation when needed, forms `L=H+1i*R+1i*K`, and obtains subspaces selected for the coil. In each subspace it projects the source, coil, and Liouvillian, then evaluates and sums the coil response at each frequency `omega` by solving the shifted Liouvillian system with right-hand side `rho0_subs` and pairing the result with `coil_subs`.

In linear mode, zero track elimination follows the detector under the adjoint propagator: `exp(-1i*L*t)'=exp(1i*L'*t)`. Passing `-L'` to `reduce` screens for states that can feed the coil, including the reactant when detecting the product of an irreversible reaction. The projected frequency-domain solve still uses `L`.

## Identity directions and reaction coupling in linear mode

In Liouville space, concentration-independent unit vectors identify each substance's identity sector. Spatial contexts supply `parameters.spc_dim`; identities are then embedded in every coordinate of the space-times-spin basis. After subspace projection and normalisation, both directions of coupling between identity and spin order are checked against `spin_system.tols.liouv_zero`.

Only a decoupled identity sector is removed from the initial and detection states and shifted by `-1i*U*U'` in the Liouvillian (one inverse second). This lifts stationary identity poles without changing the spin-order resolvent. If either coupling is nonzero beyond the tolerance, as can occur for selective reactions, the original states and Liouvillian are retained. This is not a general treatment of singular spin-order modes: the relaxation requirement still applies, and coupled stationary modes are not regularised.

Wavefunction inputs do not have a Liouville identity sector and bypass unit-state construction. Hilbert-space density-matrix inputs are converted by `sim2liouv` before this treatment.

## Frequency and output axes

- `parameters.sweep` is a two-element frequency interval in Hz.
- `parameters.npoints` sets the number of points. The code forms `2*pi*linspace(sweep(1),sweep(2),npoints)'`, so the interval is converted to angular frequency for the resolvent.
- The returned `spectrum` is a complex column vector with `npoints` entries, one per equally spaced requested frequency. No time axis or FID is returned.
- At least two frequency points are required. In linear mode only, multiplication by `abs(diff(sweep))*npoints/(npoints-1)` matches the unnormalised FFT amplitude convention.

## Inputs and relaxation condition

- Both modes require the detector `parameters.coil`; `H`, `R`, and `K` are matrices supplied by the context function.
- Linear mode requires `parameters.rho0` and non-thermalised relaxation. Negating the initial state reverses the linear signal.

## References

- [Canonical MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/slowpass.m)
- [Spinach Wiki: slowpass.m](https://spindynamics.org/wiki/index.php?title=slowpass.m)

## Saturated mode

Set `parameters.mode='saturated'` to solve the driven steady state at each offset. Select one isotope with `parameters.spins` and specify its nutation frequency in Hz with `parameters.irr_powers`. The thermal source replaces `rho0`. The complex detector expectation includes the pinned populations and has no FFT scaling.

Requires sphten-liouv, explicit matrices, thermalised relaxation, and a unique stationary solution after each substance population is fixed. Population-changing kinetics are rejected. Spin-only contexts and gridfree with its uniform orientational distribution are supported; other spatial contexts and orienting potentials are outside the contract. Keep longitudinal and both transverse coherence orders in the basis. State space reduction runs from the detection state, as in linear mode.

Both modes share one solver. Saturated mode adds the irradiation term, sweeps the longitudinal commutator of the irradiated isotope instead of the identity, pins the unit states at substance concentrations, uses their thermalised relaxation column as the right-hand side, and then removes the unit states from the dynamics. Each reduced subspace goes to GPU backslash when `gpu` is enabled. Otherwise, a linear-mode single right-hand side with more than 5000 coordinates goes to GMRES, preconditioned by an incomplete LU factorisation at the mid-sweep frequency, and everything else uses CPU backslash. MATLAB’s `gmres` prints its own convergence diagnostic at each point; the iterate is used regardless. Saturated mode never uses GMRES: the offset operator is zero on zero-quantum coordinates, which leaves zero pivots in that factorisation.

The three sle_esr_sat examples in examples/esr_sol_swept illustrate nitroxide microwave saturation and rotational diffusion using the parameters of Gupta, Dzikovski, and Freed, DOI 10.1007/s00723-021-01390-7. Their headers distinguish the adopted relaxation, sampling, and amplitude conventions from exact published numerical reproduction.
