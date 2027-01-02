# kernel/cce/cce_pair_product.m

The eight-argument numerical entry point evaluates all unordered pairs of a spin-½ bath with supplied longitudinal hyperfine coefficients and a sparse lower triangle of isotropic exchange in rad/s. The [streamed calculation](cce_hahn_blocks.md) receives no exclusion mask. To exclude physical pairs from coordinate-derived interactions, use `inter.ignore` with the analytical Hahn backend of [clexpn](../contexts/clexpn.md).
