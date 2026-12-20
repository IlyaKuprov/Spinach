# examples/nmr_solids/case_studies/cp_square_vs_ramp/cp_square_vs_ramp.m

Source: [cp_square_vs_ramp.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_solids/case_studies/cp_square_vs_ramp/cp_square_vs_ramp.m)

## Model and comparison

This example simulates static-powder ¹H-to-¹⁵N cross-polarisation in the doubly rotating frame and compares fixed-amplitude, linear-ramp, and tangent-ramp irradiation. The source describes the comparison as demonstrating the advantages of ramped cross-polarisation and cites [DOI 10.1016/0009-2614(94)00470-6](https://doi.org/10.1016/0009-2614(94)00470-6). The calculation is a simulation; the script supplies no experimental signal for comparison.

The model contains ¹⁵N and ¹H, with sys.magnet set to 9.394, scalar shifts set to zero, coordinates (0, 0, 0) and (0, 0, 1.05), and temperature set to 298. The source does not state units for these assignments. It uses the sphten-liouv formalism with no basis approximation, a 6,400-point spherical powder grid, and the aniso_eq requirement.

## CP sequence and observables

A ¹H Lx excitation precedes simultaneous spin locks along ¹H Ly and ¹⁵N Lx. The ¹⁵N Lx coil measures Sx immediately after excitation and after each of the 500 spin-lock steps of 2 µs. Both panels show elapsed CP contact time in seconds.

The fixed profile assigns 50 kHz to both irradiation channels for all 500 steps. The linear profile ramps ¹H from 50 kHz to zero and ¹⁵N from zero to 50 kHz over 500 samples. For the tangent profile, the code forms tan(linspace(−1.4, 1.4, 500)), shifts it to start at zero, normalises its maximum to one, then applies the reversed and forward profiles to the two channels with the same 50 kHz maximum.

## Output

The left panel shows the two applied nutation frequencies in Hz for each profile (500 samples from 2 µs to 1 ms). The two constant traces coincide. The right panel shows three real, powder-averaged ¹⁵N Sx contact curves (501 samples from zero to 1 ms). The source does not supply measured data or a numerical comparison metric.
