# free_evolution

Syntax: [answer,aux]=free_evolution(spin_system,parameters,H,R,K).

The selected transition supplies the default initial state and receiver for free evolution. Override the state with `parameters.rho0` or `parameters.preparation` and the receiver independently with `parameters.coil` in `clexpn`. Direct retained-cluster calls accept separate `parameters.preparation` (`states`, `spins`) and `parameters.detection` (`operators`, `spins`) descriptors. A detector nested in the preparation is ignored.

`times` contains elapsed seconds. Normalised signals use the actual complex initial detector response; density output is time-by-column-vectorised observed density and is never normalised as a signal.

This experiment rejects sequence, drive, refocusing, train, and pump fields, including empty raw event arrays. Use finite_drive for finite controls, refocusing_train for ideal trains, or hahn_echo for a Hahn experiment. Shared preparation, propagation, detection, and numerical diagnostics are implemented by cce_acquire; that service accepts native declarations only, not a legacy event-field interface.

Conventional generators obey L=H+1i*R+1i*K. Hilbert evolution reuses one eigensystem. Generalised Liouville evolution uses the stock step action or the explicit stock propagator choice, with its established absolute floating-point estimate. Projected evolution carries a coherence block, not a physical density. For coherent projected Hilbert FIDs with default transition detection and no bath operator, the ordered product `trace(ua*rho*ub')` gives the bath trace at zero time and the error bound uses spectral residuals and the bath dimension. Projected `zeeman-liouv` instead propagates the vectorised coherence with a single generator and reports a floating-point estimate even without jumps. Detection follows the actual complex receiver and normalisation reference.

The optional aux carries absolute error bounds and applicable eigensystem, orthogonality, Hamiltonian, and backend evidence. The cce_acquire knowledge entry retains the detailed numerical conventions for all shared branches. At truncated cluster order, elementwise density reduction need not preserve positivity.

Elapsed times and the absence of control descriptors are checked locally before acquisition.
