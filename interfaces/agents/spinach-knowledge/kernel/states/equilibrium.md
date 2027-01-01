# kernel/states/equilibrium.m

- MATLAB implementation: [kernel/states/equilibrium.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/states/equilibrium.m)

## Purpose

Return the Boltzmann thermal-equilibrium density matrix (Hilbert space) or state vector (Liouville space) for the configured spin-system temperature. The full interface is `rho=equilibrium(spin_system,I,Q,euler_angles)`, but the accepted call forms are one, two, or four arguments:

- `rho=equilibrium(spin_system)` builds the Hamiltonian internally under the `'labframe'` assumption and uses its isotropic part.
- `rho=equilibrium(spin_system,I)` uses the supplied isotropic Hamiltonian only.
- `rho=equilibrium(spin_system,I,Q,euler_angles)` adds the anisotropic contribution at the requested orientation.

A three-argument call is not implemented.

## Inputs and constraints

- Multi-substance Zeeman systems use local vectorised identities in Liouville space and independently trace-normalised blocks in Hilbert space. All three call forms retain the single-substance algorithms.
- `spin_system` must have a temperature in `spin_system.rlx.temperature` (configured through `inter.temperature`); an empty or exactly zero temperature is rejected. The routine uses `hbar/(kbol*T)` from the configured physical constants.
- `I` is numeric: the isotropic Hamiltonian in Hilbert space, or its **left-side product superoperator** in Liouville space. In Liouville calculations, neither `I` nor anisotropic terms may be supplied as commutation superoperators.
- For the four-argument form, `Q` is a cell array of anisotropic Hamiltonian terms and `euler_angles` is a real three-element vector in radians, giving the system orientation relative to the input orientation. The orientation-dependent term is added to `I`.
- In segmented systems, the assembled Hamiltonian (after adding the orientation-dependent contribution, when supplied) must be block diagonal by substance. Any nonzero cross-substance block raises `Spinach:equilibrium:crossSubstanceHamiltonian` before propagation.
- Hamiltonians `I` and `Q` generated with `hamiltonian.m` must use the `'labframe'` assumption.

## Numerical mechanism and limitations

Each substance has its own partition function. With `beta=hbar/(kbol*T)`, its physical density is `c*exp(-beta*H)/trace(exp(-beta*H))`. Concentration `c` enters only after normalisation. At infinite temperature the result is `unit_state`, including for empty and spin-free substances.

In each Liouville block the unweighted unit is the scalar tensor coordinate or the vectorised identity. A nonzero Hamiltonian whose action on that unit vanishes to round-off relative to its own scale raises `Spinach:equilibrium:notLeftProduct` with the substance number. This detects commutators, not every possible invalid product. A zero Hamiltonian is valid and gives the maximally mixed block.

The Liouville calculation subtracts a common energy offset and uses `step` over bounded imaginary-time intervals, dividing out each block's accumulated partition factor between intervals. This avoids calculating an exponentially large or small unnormalised density. A non-finite propagation result is an error, and so is a state that has not converged to the ground state after 20000 intervals of unit norm: use `zeeman-hilb` when the energy range is that wide. In Hilbert space the calculation uses an imaginary-time propagator with trace-normalised squaring for each substance. The clean-up spacing is divided by the scaling factor because squaring amplifies differences in log population ratios. A final trace normalisation follows clean-up. Physical populations smaller than the numerical accuracy need not be resolved. Absolute zero remains unsupported.

Source and credits: [Spinach Wiki: equilibrium.m](https://spindynamics.org/wiki/index.php?title=equilibrium.m). Luke Edwards and Ilya Kuprov (contact details are in the source file).

Wavefunction equilibrium is explicitly rejected by `Spinach:equilibrium:wavefunction`; a finite-temperature mixed state is not a single ket.
