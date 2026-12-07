# kernel/utilities/rotor_orient.m

- Signature: `H=rotor_orient(Q,rotor_axis,euler_angles,rotor_phases)`

`rotor_orient` evaluates the anisotropic Hamiltonian contribution of one crystallite on a spinning rotor at each requested rotor phase. It is the spinning counterpart of [orientation.m](../orientation.md): `Q` is the rotational basis returned by `hamiltonian.m`, and the isotropic part is added by the caller.

For each spherical rank the Wigner matrix is the product of three rotations, applied to the crystallite from right to left: its orientation in the rotor frame at rotor phase zero (`euler_angles`, ZYZ, radians), the turn around the rotor axis by the rotor phase, and the tilt of the rotor into the laboratory frame. The tilt angles come from `rotor_axis`, a non-zero three-element vector in the laboratory frame, through `cart2sph`, so that only its direction matters; the magic angle is `[sqrt(2/3) 0 sqrt(1/3)]`. This is the `'rotor'` frame convention of [rotor_stack.m](rotor_stack.md), and both that function and [mas_drifts.m](../optimcon/mas_drifts.md) call this one. Only non-empty components of `Q` are accumulated. Unlike `orientation.m`, the result is not symmetrised: the `se_dnp_h+` and `se_dnp_h-` assumption sets produce components that are not Hermitian, and a caller that knows its operator to be Hermitian applies `(H+H')/2` itself.

`rotor_phases` may be any real array; the output is a cell array of the same size. The phases need not be equally spaced or cover a rotor period, so the function serves piecewise-constant pulses (phases at slice midpoints), two-node integrators (phases at slice edges), and arbitrary initial rotor phases alike. The rotations that do not depend on the rotor phase are computed once per call.

A tilt by minus the polar angle around the laboratory Y axis, used by some other packages, differs from this convention by a rotation of π around the magnet axis and a shift of π in the rotor phase. A secular Hamiltonian is invariant under the former, so such data are matched by adding π to the rotor phase.

The same linear action applies in Hilbert and Liouville space. The source check requires a cell array `Q`, a non-zero real three-element axis, three real Euler angles, and finite real phases.

## References

- MATLAB source: [`kernel/utilities/rotor_orient.m`](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/rotor_orient.m)
- Spinach Wiki: [`rotor_orient.m`](https://spindynamics.org/wiki/index.php?title=rotor_orient.m)
