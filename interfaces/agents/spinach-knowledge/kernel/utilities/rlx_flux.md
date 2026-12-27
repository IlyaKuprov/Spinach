# kernel/utilities/rlx_flux.m

`F=rlx_flux(spin_system)` constructs the point-to-point magnetisation flux relaxation superoperator from validated `rlx.flux_rate` and `rlx.flux_type` fields and compiled local basis descriptors. Each compiled record holds source, destination, and the nonzero rate. A diagonal record has no transfer to a different spin but still drains source correlations in the intermolecular model.

When invoked with zero rates, the zero-flux path returns an allocated zero generator. Nonzero flux requires `sphten-liouv`. Intramolecular flux preserves transferred correlations; intermolecular flux drains source correlations and transfers single-spin terms. Direct-sum blocks use local spin membership and offsets. `relaxation` adds this contribution after spin thermalisation and bosonic dissipation, or returns it alone when neither ordinary spin relaxation nor mode dissipation is active. Selecting only `'flux'` retains mode damping and dephasing in Liouville space.

Transfer requires `'flux'` in `spin_system.rlx.theories`; stored rates alone do not enable it. With an empty theory list and no active mode dissipation, `relaxation` also calls `rlx_flux`, which then returns zero.

Within a substance, intramolecular transfer moves the source tensor to the destination without changing any spectator site or tensor label. The endpoint swap must pair all eligible correlations bijectively, irrespective of basis row order. Orders containing both endpoints are stationary.
