# Continuous-wave saturation transfer

Call `liquid(spin_system,@sat_transfer,parameters,'nmr')` on a static, high-field liquid-state model in either Liouville representation. The result is the detection overlap after a single rectangular irradiation, with independent offsets in rows and nutation frequencies in columns. Evolution includes relaxation and exchange throughout the pulse. The additional signed offsets follow `frqoffset`: a shift in ppm can be converted with `ppm2hz`, including the sign of the gyromagnetic ratio. The experiment assumes a drift invariant to a change of the irradiated channel’s rotating frame.

Small, stiff few-pool models use the kernel’s direct small-matrix propagator. Larger spin systems, or a lower user-specified Krylov threshold, go through destination-screened final-state evolution with the kernel’s ordinary reduction and propagation policy.

The receiver and preparation determine which exchanging pool is visible. `state` weights preparation by concentration; `coil_state` does not weight the receiver. Use zero duration for an initial-intensity reference, or zero RF at the same duration for a delay-matched reference. These denominators differ when longitudinal order decays. The sequence does not take an absolute value or normalise the signal.

For a phase-cycled difference between opposite preparations, an affine recovery term common to both scans cancels. Absolute water Z-spectra instead require recovery toward the appropriate thermal state and the full initial state.
