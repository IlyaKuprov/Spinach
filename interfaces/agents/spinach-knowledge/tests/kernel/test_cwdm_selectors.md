# tests/kernel/test_cwdm_selectors.m

Tests Haberkorn and Jones–Hore selector loss against independent Hilbert-space projectors on a generic positive radical-pair density matrix. It checks nuclear product arrival after electronic partial tracing, channel-resolved concentration balance, and equivalence of named selectors to user-supplied local left/right product matrices.

With an IK-0 level-one reactant, both loss models and their product maps must equal the corresponding complete generator restricted to the retained rows and columns.

The integrated CIDNP transport test adds a noncommuting electron–nuclear Hamiltonian. An independent augmented Hilbert generator integrates the singlet-projected nuclear source and the triplet sink; the direct-sum trajectory and nuclear product observable must agree to `1e-10` in the test norm. Converter blocks are divided by their Hilbert dimensions explicitly, so physical traces equal concentrations.

This is a small analytic T14/T15 acceptance case, not the seven-example WP0 radical-pair regression.

The same selective product-arrival trajectory is checked through `evolution` with default reductions and with ZTE enabled. Initially empty product blocks must remain reachable; the comparison detects inappropriate factorisation into independent substance irreps.

Detection and reference operator vectors use the three-argument unweighted `coil_state` primitive.

The RYDMR boundary checks reject tracked products and BiCG breakdown by identifier and retain the analytic unit singlet yield for untracked recombination without spin mixing, including an initially empty pair pool. The exponential route is checked in both Liouville formalisms and Hilbert space against the integrated unmixed and damped singlet probabilities with unrelated substances present.
