# kernel/utilities/v2fplanck.m

## Purpose

`v2fplanck.m` translates a stationary 3D velocity field and a diffusion tensor field into a Fokker-Planck evolution generator for use in Spinach spin dynamics simulations.

## Mathematical action

The spatial generator represents advection and diffusion on one to three voxel axes. A uniform velocity component multiplies its translation generator `F_i`; a spatially varying component contributes `diag(F_i*u_i)+diag(u_i)*F_i`, including the velocity-gradient term. Missing velocity components are zero. A constant diagonal component contributes `1i*D_ii*∂²_i`. Mixed and spatially varying components contribute `-1i*F_i*diag(D_ij)*F_j`. These are spatial transport terms, not spin Hamiltonian terms.

On even axes, centred and Fourier first derivatives annihilate alternating magnetisation. Direct second derivatives avoid this null mode for constant diagonal coefficients supplied as either `diff` or voxel fields. At spacing h and unit diffusivity, the alternating mode decays at 4/h² for the three-point stencil and π²/h² for Fourier differentiation. Variable diagonal coefficients retain the first-derivative limitation.

For the flow and gradient-product discretisations the spatial operator is tensored with the spin identity of dimension `bas.offsets(end)`, covering the full substance direct sum; in three dimensions its direct-product ordering is Z⊗Y⊗X⊗Spin. `F` is a sparse numeric matrix by default. Only when `spin_system.sys.enable` contains `'polyadic'` are the spatial derivative operators kept polyadic and the result polyadic. With Fourier derivatives, that result has implicit FFT cores and is action-only: `inflate()` cannot materialise it. Disable polyadics for a sparse numeric generator. Finite-difference polyadics remain materialisable.

## Valid parameter domain

For `fourier` and `period`, `parameters.npts` contains one to three integer voxel counts, each at least 10; `parameters.dims` supplies the same number of positive spatial extents. The derivative scheme is `fourier` or periodic finite differences with a positive stencil size no greater than 7. Constant `parameters.diff` (nonnegative scalar or symmetric positive-semidefinite tensor) and voxel-wise tensor components are alternative specifications, not simultaneous inputs; a 3D voxel-wise tensor requires all nine Cartesian components.

For pure isotropic diffusion on a mask, supply three voxel counts (one is permitted on a uniform axis), `deriv={'faces','reflecting'}` or `{'faces','periodic'}`, and a logical `mask` of those dimensions. `diff` is a scalar or a row in chemical substance order. The generator is `1i` times the masked voxel Laplacian tensored with the diffusivities of the corresponding spin-basis blocks. This option uses nearest-face fluxes and does not accept advection or tensor fields.

## Inputs and outputs

**Inputs:**

- `spin_system` — the Spinach spin system object.
- `parameters` — a structure containing:
  - `parameters.u` — X components of velocity vectors for each voxel, m/s; a scalar specifies spatially uniform flow along X.
  - `parameters.v` — Y components of velocity vectors for each voxel, m/s; a scalar specifies spatially uniform flow along Y.
  - `parameters.w` — Z components of velocity vectors for each voxel, m/s; a scalar specifies spatially uniform flow along Z.
  - `parameters.diff` — diffusion coefficient or 3x3 tensor, m^2/s, for spatially uniform diffusion.
  - `parameters.dxx` ... `parameters.dzz` — Cartesian components of the diffusion tensor for each voxel. In one dimension, `parameters.dxx` is a column with one entry per voxel, even for a constant field.
  - `parameters.dims` — dimensions of the 3D box, meters.
  - `parameters.npts` — number of points in each dimension of the 3D box.
  - `parameters.deriv` — `{'fourier'}` uses Fourier differentiation matrices; `{'period',n}` requests n-point central finite-difference matrices with periodic boundary conditions.

**Outputs:**

- `F` — the spatial Fokker–Planck generator, sparse numeric by default or polyadic when that feature is enabled.

## References

- Source code: [https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/v2fplanck.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/v2fplanck.m)
- Spinach Wiki: [https://spindynamics.org/wiki/index.php?title=v2fplanck.m](https://spindynamics.org/wiki/index.php?title=v2fplanck.m)
