# kernel/utilities/spher_harmon.m

## Purpose

Evaluates spherical harmonics Y(l,m,theta,phi) at user-specified polar and azimuthal angles.

## Behaviour

- Syntax: `Y=spher_harmon(l,m,theta,phi)`.
- Input consistency is enforced by an internal `grumble` subfunction, which errors out when: `l` is not a non-negative real integer; `m` is not a real integer in the interval `[-l,l]`; `theta` or `phi` is not numeric and real.
- Schmidt-normalised associated Legendre functions are obtained with MATLAB's `legendre(l,cos(theta),'sch')`, reshaped to `[l+1 numel(theta)]`, and the row `abs(m)+1` is extracted and reshaped back to the size of `theta`.
- The spherical harmonic is assembled as `sqrt((2*l+1)/(4*pi))*S.*exp(1i*m*phi)`; for nonzero `m` an additional division by `sqrt(2)` is applied.
- If `m>0` and `m` is odd, the sign of `Y` is flipped.

## Convention

The result is the standard complex spherical harmonic with the Condon-Shortley phase. MATLAB's Schmidt semi-normalised functions carry no Condon-Shortley phase and an extra factor of `sqrt(2)` at non-zero order; the division by `sqrt(2)` and the sign flip at positive odd `m` remove both differences. Consequently:

- the functions are orthonormal under integration over the unit sphere with the measure `sin(theta)*dtheta*dphi`;
- negative orders obey `Y(l,-m)=(-1)^m*conj(Y(l,m))`;
- for example, `Y(1,0)=sqrt(3/(4*pi))*cos(theta)`, `Y(1,1)=-sqrt(3/(8*pi))*sin(theta)*exp(1i*phi)`, and `Y(2,2)=sqrt(15/(32*pi))*sin(theta)^2*exp(2i*phi)`.

## Inputs and outputs

Inputs:

- `l` — L quantum number; non-negative real integer.
- `m` — M quantum number; real integer from `[-l,l]`.
- `theta` — array of theta angles in radians; numeric and real.
- `phi` — array of phi angles in radians; numeric and real.

Output:

- `Y` — array of spherical harmonics evaluated at the specified angles.

## References

- Source: <https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/spher_harmon.m>
- Spin Dynamics Wiki: <https://spindynamics.org/wiki/index.php?title=spher_harmon.m>
