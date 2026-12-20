# etc/textbook/r1csa2tauc.m

- MATLAB implementation: [etc/textbook/r1csa2tauc.m](https://github.com/IlyaKuprov/Spinach/blob/main/etc/textbook/r1csa2tauc.m)

- Signature: `tauc=r1csa2tauc(R1,del_sq,B0,isotope)`

## Purpose

Returns the two rotational correlation-time candidates compatible with a longitudinal CSA relaxation rate under the quadratic relation implemented here.

## Inputs

All four arguments are required; there are no defaults.

- R1 — positive real numeric scalar rank-two longitudinal CSA rate in s⁻¹ at the bare Zeeman frequency `abs(B0*spin(isotope))`. Exclude the rank-one contribution and the isotropic frequency shift used by `rlx_csa`.
- del_sq — positive real numeric scalar second-rank invariant of the CSA. It is the dimensionless squared invariant of fractional shielding: pass the second output of [blinv.m](https://spindynamics.org/wiki/index.php?title=blinv.m) applied to `1e-6*Z_ppm`, not to the unconverted ppm tensor.
- B0 — real numeric scalar magnetic field, in tesla. The input check does not require it to be positive or nonzero, but the calculation requires a nonzero Zeeman frequency.
- isotope — character array naming the isotope, for example '1H'.

## Calculation and output

For `omega=abs(B0*spin(isotope))`, the maximum rate is `peak=del_sq*omega/15`. Writing the discriminant as `(peak-R1)*(peak+R1)` avoids forming the fourth power of the frequency, which overflows in single precision for protons at 20 T.

The plus branch gives the larger root without cancellation. The smaller follows from the root product `1/omega^2`. The two times are returned in seconds as an ascending row vector and coincide at the maximum rate. The source raises its “no real solutions” error only when both computed components are non-real; it does not require both candidates individually to be real before returning.

## Source

[Spinach Wiki: r1csa2tauc.m](https://spindynamics.org/wiki/index.php?title=r1csa2tauc.m).
