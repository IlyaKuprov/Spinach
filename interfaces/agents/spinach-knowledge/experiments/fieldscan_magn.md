# experiments/fieldscan_magn.m

- MATLAB implementation: [experiments/fieldscan_magn.m](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/fieldscan_magn.m)

Source: https://spindynamics.org/wiki/index.php?title=fieldscan_magn.m

Signature: [fields,z_magn]=fieldscan_magn(spin_system,parameters).

This simulates the spin system's total z magnetic moment during a finite-speed magnetic-field sweep. For the fixed requested orientation, it constructs lab-frame Zeeman and coupling Hamiltonians and a z magnetic-moment observable from the rotated g tensors and spin operators. The initial density operator is thermal equilibrium at the starting field, normalised to unit trace. The single-substance moment is independent of concentration, including the infinite-dilution limit. Mixtures use mole fractions and need a positive total concentration. If parameters.nstates is supplied, the calculation is projected into the corresponding low-energy subspace without reweighting the retained populations.

The field grid is linear between the requested endpoints. With npoints samples and total sweep_time, the time increment is dt=sweep_time/(npoints-1). At each sample the code records real(hdot(rho,mz)) and propagates the state with the propagator for the instantaneous field-dependent Hamiltonian. The dimensionless spin operators are weighted by the negative third row of each rotated g tensor, so the moment is in Bohr magnetons, not bulk magnetisation in A/m.

Required inputs:

- parameters.fields: two ascending endpoints in tesla.
- parameters.npoints: number of field samples; at least two are needed for the source's npoints-1 time-step denominator.
- parameters.orientation: three Euler angles [alp bet gam] in radians.
- parameters.sweep_time: total sweep duration in seconds; the source requires it to be positive.
- spin_system: must use zeeman-hilb formalism and be constructed with `sys.magnet=1` tesla. The scan multiplies the unit-field Zeeman Hamiltonian by the requested field while leaving the couplings unchanged. The optional parameters.nstates is a positive integer specifying the low-energy active-space size.

Return values: fields is the sampled magnetic-field axis in tesla and z_magn is the total z magnetic moment of the modelled spin system in Bohr magnetons at each field. This is not, by itself, a DNP/hyperpolarisation protocol or an imaging acquisition: the source contains no RF irradiation, polarisation-transfer step, spatial encoding, or explicit relaxation/kinetics input during the sweep.

Limit: the model is the finite-rate coherent field sweep from a thermal starting state at one fixed orientation, with optional low-energy projection. It is not a claim about measured magnetisation or experimental enhancement.
