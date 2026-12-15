# test_clexpn_context

Syntax: `result=test_clexpn_context()`

Tests natural numeric output, bitwise standard-signature dispatch, projected/generalised agreement, and recursive and full-bath interlaced factors.

The bath-pumped Hahn contract is checked at five pump placements (including both endpoints and a pulse coincident with refocusing), against the analytic Ising pair. Mixed and sampled no-field ensembles allow exterior selected spins in omitted clusters. Static exterior conditioning remains rejected. All pump selector fields have rejection checks.

## Native interface

The recursive interlacing checks use a native compiled model, the context-produced ensemble, and free_evolution. Generalised amplitudes remain unnormalised in this physical fixture. Explicit probability rows retain the same state order and weights. The native complete-bath record is checked to cover one assignment per physical configuration, using the product of bath multiplicities; native records retain the conditional response in `value` and the separately reduced quotient in `factor`. The recursive pair factor must equal its conditional response times the conditioned empty-cluster response divided by the product of the two conditioned singleton responses.

Regression coverage includes native bath-radius exclusion and inclusive boundary selection, and transition-derived observable detection without an explicit coil.
