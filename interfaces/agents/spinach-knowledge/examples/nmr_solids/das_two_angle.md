# examples/nmr_solids/das_two_angle.m

Carries each crystallite and its rotor phase through a lab-frame axis jump, keeping the spin state and receiver on fixed laboratory axes and measuring coherence relative to the carrier. For the secular carbon-13 CSA, the coherence is an eigenmode at every rotor phase, so its phase is obtained by integrating the five harmonics of the native Spinach Hamiltonian. The example checks equal-axis composition and compares the jumped trace with independent Cartesian midpoint evolution.

The example uses a rank-17 three-angle quadrature. For the displayed time grid, refining to rank 23 changes the two complex coherences by at most 1.1e-9.
