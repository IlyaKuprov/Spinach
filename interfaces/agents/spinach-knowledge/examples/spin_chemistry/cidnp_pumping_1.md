# examples/spin_chemistry/cidnp_pumping_1.m

- Signature: `cidnp_pumping_1()`
- Source: [examples/spin_chemistry/cidnp_pumping_1.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/spin_chemistry/cidnp_pumping_1.m)

## Purpose

Builds the relaxation-and-pumping matrix used for an active-space projection. The model relates to Equation 2 of the paper on chemically amplified NOEs ([DOI 10.1016/j.jmr.2004.01.011](https://doi.org/10.1016/j.jmr.2004.01.011)). Despite its directory and filename, this function does not evolve a radical pair or calculate a recombination yield.

## Spin system and relaxation model

- The system contains one proton and one fluorine at `sys.magnet=14.1` T. Scalar shifts are zero; the source labels the fluorine chemical-shift-anisotropy input as DFT and sets its principal values to `[-47 -16 63]` with zero Euler angles. It labels the coordinates as DFT and the scalar coupling as experimental; the coupling is `50` Hz. No coordinate or anisotropy units are stated in the script comments.
- Relaxation is Redfield with secular terms retained, `tau_c=110e-12` s, equilibrium setting `IME`, and temperature value `298` as passed to Spinach. The basis uses `sphten-liouv` with approximation `none`.
- After constructing the relaxation matrix `R`, the function forms and normalises the unit, proton-Z, fluorine-Z and product-Z operators. The pumping rates are 1.3 proton and 34.0 fluorine thermal polarisations per second. Each rate is multiplied by the equilibrium projection onto its own normalised Z operator before calling `magpump`, so pumping and IME recovery use the same absolute coordinates.

## Matrix output

The printed matrix is the generator `G=P'*R*P` in the normalised basis `P=[U Hz Fz -HzFz]`. Equation 2 uses positive `2HzFz` and an overall minus sign before the rate matrix. In matching units the corresponding rate block is `-D*G(2:4,2:4)*D` with `D=diag([1 1 -1])`.

For unit identity coefficient, `G(2:4,1)` is the affine source, including both IME thermalisation and pumping. Shifting the spin coordinates to deviations from the unpumped equilibrium `x_eq` adds `G(2:4,2:4)*x_eq` to that source before the product sign change, cancelling the equilibrium contribution. There is no initial density operator, field sweep, time evolution or recombination kinetics in this script; describing it as a radical-pair reaction model would go beyond the code.
