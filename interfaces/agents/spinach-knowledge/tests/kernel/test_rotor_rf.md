# tests/kernel/test_rotor_rf.m

The registered test `kernel/rotor_rf` checks that a complex RF gain mixes only the X and Y samples of its own channel and pulse interval. For a two-tap electronics filter followed by the gain, the product of their sparse real Jacobians must reproduce a central difference. Because the composed map is linear, a displacement comparable to the waveform avoids cancellation without introducing truncation error.

A one-proton optimal-control problem pairs each of two drifts with its own gain and gives the drifts unequal weights. The linked objective must agree with a weighted mean of independent matched trajectories; the roundoff intervals of the linked objective and the unlinked objective, which also includes mismatched trajectories, must be disjoint. A unit-gain map must preserve the bare transfer on the same weighted drifts within the roundoff budget for their weighted sums. The public gradient must vanish at a frozen input and agree with a centred difference along a reproducible random unit direction on the remaining inputs. For spin one half, the integrated transverse RF perturbation bounds the rotation per unit displacement; its cube bounds the third directional derivative in units of the maximum spin overlap.

Single-precision gains are checked for a sparse single-precision Jacobian and exact agreement between its action and the RF map.
