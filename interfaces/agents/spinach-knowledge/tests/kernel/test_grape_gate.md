# tests/kernel/test_grape_gate.m

The registered test `kernel/grape_gate` checks the phase-insensitive gate objective of a single proton. A phase multiple of the identity must score one. Three unequal dwells with noncommuting transverse controls distinguish the ordered gate product from its reverse. The dense exponential reference and the public objective are compared within the roundoff of their products and squared trace overlaps.

A centred difference checks the public waveform gradient along a direction that changes both controls. Its step scales with the waveform-to-direction norm ratio and the cube root of machine precision. The slope tolerance includes cancellation in the two fidelity values and the cubic Taylor remainder: the third directional derivative of the squared overlap is bounded by the cube of twice the integrated directional Hamiltonian norm.

The test also checks equality of the value-only and gradient objective paths, equivalence of omitted and expressly disabled gate options, and rejection of unsupported physical terms, non-square fidelity, and malformed unitary targets.
