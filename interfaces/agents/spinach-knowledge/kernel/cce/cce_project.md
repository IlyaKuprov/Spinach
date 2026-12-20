# kernel/cce/cce_project.m

## Native role and invocation

Expert conditional observed-manifold projection for compiled retained Hamiltonians. The native context requests projected generators through cce_generators.

Public simulations enter through `clexpn(spin_system,pulse_sequence,parameters,assumptions)` with a registered experiment.

Internal/expert signature: `manifolds=cce_project(spin_system,parameters)`. Engine records are not public experiment parameter structures.

[MATLAB source](../../../../../kernel/cce/cce_project.m)

## Purpose

Project an observed-spin system onto two explicit orthogonal states.

## Behaviour

- Computes manifold energies, projectors, and spin expectations in observed physical-ID tensor order.
- Optionally constructs second-order susceptibilities in the observed eigenbasis. The correction contracts ordered bath operators. Both susceptibilities are zero when disabled.
- Second order is off unless enabled; only projected `cce`/`mecce` accept it, and declared gap and overlap tolerances reject unresolved projections.

## Inputs and outputs

**Inputs**

- `spin_system` — spin system returned by `cce_compile`.
- Supply resolved parameters: `parameters.observed` lists physical spin IDs in product order; `parameters.cce.bath_spins` and `parameters.cce.backend` are required even for the isolated observed system. The stock backend (including automatic selection) needs `parameters.orientation`, a three-angle row in radians.
- `parameters.transition.alpha` and `parameters.transition.beta` are orthonormal finite double columns of length equal to the product of observed spin multiplicities.
- `parameters.cce.second_order.enabled` is a required logical scalar (`cce_options` defaults it to false). When true, set `parameters.cce.approximation='projected'` and supply finite scalars `parameters.cce.second_order.gap_tolerance` (positive, rad/s) and `parameters.cce.second_order.overlap_tolerance` in [0,1). Omit both tolerances when disabled.

**Outputs**

- `manifolds` — alpha/beta state, projector, energy, expectations, and susceptibility records, with the observed Hamiltonian, observed IDs, eigenvalues, source hash, and second-order flag.

Validation is local to this service and its consumed numerical records. Public experiment and approximation options are validated by `cce_options` before native context dispatch.
