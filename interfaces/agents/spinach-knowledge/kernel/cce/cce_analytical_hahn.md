# kernel/cce/cce_analytical_hahn.m

The analytical Hahn backend of [clexpn](../contexts/clexpn.md) streams the complete secular pair product for a projected electron transition and a bath of identical spin-½ nuclei. Set `sys.tols.prox_cutoff=0` so that coordinate-derived dipoles are not also built into the coupling network.

For a located electron, let `n` be the field direction in the molecular frame and `u` the unit vector from the electron to a nucleus. The Zeeman convention `BᵀgS` gives a longitudinal point-dipole factor `nᵀ(1−3uuᵀ)g n`, with `1` denoting the identity matrix. Transposing a nonsymmetric g tensor can change the projected moment. Explicit hyperfine tensors contribute their longitudinal components even when the electron has no coordinates.
