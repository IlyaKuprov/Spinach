# kernel/evolution.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/evolution.m) | [Spin Dynamics Wiki](https://spindynamics.org/wiki/index.php?title=evolution.m)

- Signature: `answer=evolution(spin_system,L,coil,rho,timestep,nsteps,output,destination)`

## Purpose and inputs

`evolution` propagates a supplied initial state under the supplied Hamiltonian or Liouvillian. It supports Hilbert-space density matrices and wavefunctions, and Liouville-space state vectors; the active formalism in `spin_system.bas.formalism` selects the implementation. In Liouville calculations, `rho` may be one state vector or a horizontal stack of initial state vectors. In `zeeman-hilb` it is a density matrix or a cell array of matrices as specified below; in `zeeman-wavef` it is a wavefunction or stack of wavefunctions. The Hilbert evolution branches read the single-substance approximation from `bas.approximation{1}`; `basis` permits only `none` in this formalism. In Liouville-space propagation, `coil` is the detection state (one column per channel for `multichannel`) and optional `destination` screens destination states. In Hilbert density-matrix propagation, `coil` is an observable operator and `destination` is ignored. In `zeeman-wavef`, `coil` is a reference wavefunction: `observable` and `multichannel` return overlap trajectories, not operator expectation values. Wavefunction `trajectory` rejects a stack of initial columns, and `total` is unavailable for unitary wavefunction evolution.

`timestep` is a signed increment in seconds. `final` returns the state at `nsteps*timestep`; `trajectory`, `observable`, and `multichannel` sample at `k*timestep` for `k=0,...,nsteps`. Negative increments step backwards. Neither `refocus` nor `total` uses this endpoint: input column or cell `k` in `refocus` receives `k-1` steps, and `total` ignores both timing arguments. This function has no frequency-offset or field-grid input and does not convert an offset axis to Hz: any offsets or frequencies must already be represented in `L` according to the caller's Hamiltonian/Liouvillian convention. For a manually assembled Liouville generator, the source documents `L=H+1i*R+1i*K`, where `H`, `R`, and `K` are the Hamiltonian-commutation, relaxation, and kinetics superoperators. For Hilbert-space propagation, `L` is the Hamiltonian matrix.

## Propagation direction and rule

Explicit propagators act on vectors by left multiplication, `P*rho`. Density matrices evolve on both sides, `P*rho*P'`. A single step uses `P=propagator(spin_system,L,timestep)`, whereas Hilbert-space `final` uses the full interval. Polyadic generators are forwarded to `krylov` with the supplied time step and output arguments. For Liouville calculations, automatic trajectory-level restriction and subspace splitting can reduce the working space; these are controlled by the Spinach system settings. For non-Krylov Liouville `final` the code may choose an internal optimal substep count and set its step to `(timestep*nsteps)/nsteps_opt`; this preserves the requested total duration but does not preserve the caller's individual step spacing. The Krylov path receives the supplied `timestep` and `nsteps` directly.

In Zeeman Liouville space the state rounding interval is `zte_tol` divided by the largest substance Hilbert dimension, including when trajectory screening is off. Coil rounding still uses `zte_tol`. This preserves precision for densities containing the reciprocal dimension without rescaling the measured signal.

## Output forms and dimensions

Ordinary `zeeman-hilb` Hamiltonians support only four modes. `final` returns a matrix or a cell array matching the input format. `observable` accepts either format and returns one column of `nsteps+1` samples per initial matrix. `trajectory` takes one matrix and returns a row cell array of `nsteps+1` matrices. `refocus` takes and returns a cell array of matrices. Neither `total` nor `multichannel` is supported.

For vector propagation the modes are:

- `final` returns the final state, or a horizontal stack of final state vectors.
- `trajectory` returns the state trajectory. The source rejects this option for a stack of Liouville state vectors; representation depends on the active formalism.
- `observable` returns an observable time trace as a vector for one initial state or a matrix for a stack of initial states.
- `multichannel` returns several observable traces. With a stack of initial states, the documented shape is channels-by-time-by-states; with one initial state it is a channel-by-time matrix.
- `total` returns the real part of the coil-detected integral from zero to infinity, summing `real(coil'*((1i*L)\rho))` over retained blocks. The result has one row per coil and one column per initial state; if screening removes every block, it is a zero array of that shape. Each block must be nonsingular for a unique solve. Convergence requires decay of the modes contributing to the trace, for example through relaxation or reaction loss. Undetected modes need not decay; a relaxation model alone does not guarantee convergence. The source rejects it for unitary wavefunction evolution and for polyadic generators.
- `refocus` propagates successive input vectors for zero, one, two, and subsequent steps, matching the described indirect-dimension refocusing use.

The routine returns states or observable values, not a separate time vector; the signed increment sets the sample spacing for time traces. The input contract checks that `L`, `coil`, `timestep`, and `nsteps` are numeric, that `rho` is numeric or a cell array, and that `output` is one of the listed strings.

For explicit-propagator Liouville-space GPU `refocus`, the state stack is held in full GPU storage and propagated in batches. Column n still receives n-1 steps. Allow GPU memory for the dense stack and multiplication temporaries, rather than only one state vector.

## Parallel context

The source reports Hilbert-space parallel tests through a 128-core configuration (16 nodes, 8 cores each) and notes trajectory parallelisation did not appear beneficial because of inter-thread communication ([10.1063/1.3679656](https://doi.org/10.1063/1.3679656)).
