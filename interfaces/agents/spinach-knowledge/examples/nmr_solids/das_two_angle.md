# examples/nmr_solids/das_two_angle.m

Carries each crystallite and its rotor phase through a lab-frame axis jump, keeping the spin state and receiver on fixed laboratory axes and measuring coherence relative to the carrier. For the secular carbon-13 CSA, the coherence is an eigenmode at every rotor phase, so its phase is obtained by integrating the five harmonics of the native Spinach Hamiltonian. The two axis settings have identical coherence at the jump. Equal-axis phase composition is checked to roundoff; the independent Cartesian midpoint trace is checked against the composite-midpoint error bound for the rank-two shift. The two axes must separate by more than their combined quadrature error bounds.

The example uses a rank-17 three-angle quadrature. For the displayed time grid, refining to rank 23 changes the two complex coherences by at most 1.1e-9.
