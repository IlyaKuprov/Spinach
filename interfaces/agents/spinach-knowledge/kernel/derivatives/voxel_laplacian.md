# Masked voxel Laplacian

Each open face contributes its inverse squared spacing to the two neighbouring voxels. The diagonal subtracts total outgoing flux, so each connected component conserves magnetisation and no flux enters excluded cells. Reflecting box faces are closed; periodic faces connect opposite occupied cells. Internal mask boundaries reflect in either case. A two-cell ring has two faces between the same sites.

The result has units m⁻². Multiplication by an isotropic diffusivity gives a rate; `v2fplanck` multiplies by `1i` for Spinach propagation. A curved reflecting surface is approximated by voxel faces, independently of any FFT padding used for magnetostatics.
