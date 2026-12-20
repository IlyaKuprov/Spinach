# etc/textbook/r2csa2tauc.m

- MATLAB implementation: [etc/textbook/r2csa2tauc.m](https://github.com/IlyaKuprov/Spinach/blob/main/etc/textbook/r2csa2tauc.m)

**Signature:** `tauc=r2csa2tauc(R2,del_sq,B0,isotope)`

## Purpose

Finds the three algebraic rotational-correlation-time solutions of the cubic relation implemented for a transverse CSA relaxation rate.

## Inputs

- `R2` — positive real numeric scalar rank-two transverse CSA rate in s⁻¹ at the bare Zeeman frequency `abs(B0*spin(isotope))`. Exclude the rank-one contribution and the isotropic frequency shift used by `rlx_csa`.
- `del_sq` — positive real numeric scalar, documented as the second-rank CSA invariant (see `blinv.m`). It is dimensionless squared fractional shielding: `rlx_csa` obtains it as the second output of `blinv(1e-6*Z_ppm)`, not from the raw ppm tensor.
- `B0` — real numeric scalar magnetic field in tesla. The check allows zero, but the root formula requires a nonzero Zeeman frequency.
- `isotope` — character array identifying the isotope, for example `'1H'`.

## Calculation and output

The field, rate, and invariant are promoted to double precision because even a 10 T proton frequency raised to the sixth power exceeds the single-precision range. The code obtains `omega=-B0*spin(isotope)` and evaluates three closed-form roots of the cubic (the source identifies the expressions as Mathematica-generated). The output `tauc` is a three-element vector of algebraic solutions in seconds, including complex roots; the function does not select a single positive/physical root. For the roots, it raises an error only when all three entries fail the real-valued check, with the message “no real solutions - physically impossible case.”

## Reference

[Spinach Wiki: r2csa2tauc.m](https://spindynamics.org/wiki/index.php?title=r2csa2tauc.m)
