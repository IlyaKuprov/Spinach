# tests/kernel/test_ppm_hz_roundtrip.m

## Purpose

Regression test for the chemical-shift and frequency conversion functions `ppm2hz` and `hz2ppm`, verifying that they implement the Larmor-frequency definition of chemical shift.

## Behaviour

- Announces the test target with `fprintf('TESTING: Chemical-shift frequency conversion\n')`.
- Creates a regression test result via `new_test_result` with target `kernel/ppm_hz_roundtrip`, description `Chemical-shift frequency conversion`, and the requirement that `ppm2hz` and `hz2ppm` implement the Larmor-frequency definition.
- Uses a base field `B0=14.1` and chemical shifts `ppm=[-2.5 0 3.0 12.0]`.
- Checks the explicit frequency formula `nu = delta*1e-6*gamma*B0/(2*pi)` for proton shifts: reference frequencies `hz_ref=1e-6*ppm*(B0*spin('1H')/(2*pi))` compared against `ppm2hz(ppm,B0,'1H')` with tolerances `1e-9` (absolute) and `1e-14` (relative), message `chemical shift in ppm is fractional Larmor offset`.
- Checks the inverse conversion for protons: `hz2ppm(hz_obs,B0,'1H')` compared against the original `ppm` with tolerances `1e-12` and `1e-12`, message `frequency-to-ppm conversion is the algebraic inverse`.
- Checks sign preservation for negative magnetogyric ratios using `15N`: reference `hz_ref=1e-6*ppm*(B0*spin('15N')/(2*pi))` compared against `ppm2hz(ppm,B0,'15N')` with tolerances `1e-9` (absolute) and `1e-14` (relative), message `negative-gamma nuclei must produce negative offsets for positive ppm`.
- Checks the inverse conversion for `15N`: `hz2ppm(hz_obs,B0,'15N')` compared against the original `ppm` with tolerances `1e-12` and `1e-12`, message `inverse conversion must preserve the sign convention`.
- Independent of the isotope lookup used by the formula references, proton offsets must have the same signs as the supplied shifts, and `15N` offsets must have opposite signs, with zero preserved for both isotopes.
- `test_close` requires `norm(observed(:)-reference(:),2)<=abs_tol+rel_tol*max(1,norm(reference(:),2))`, with the absolute tolerance first. Independent sign checks use `test_true`.

## Inputs and outputs

- `result` — regression test result with explanatory messages, returned by the function.
- The function takes no inputs.

## References

- Source: [tests/kernel/test_ppm_hz_roundtrip.m](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_ppm_hz_roundtrip.m)
