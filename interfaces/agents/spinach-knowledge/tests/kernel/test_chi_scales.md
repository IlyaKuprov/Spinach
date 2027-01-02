# tests/kernel/test_chi_scales.m

The spin-half Curie response in Å³ and traceless hyperfine shifts in ppm use the same SI constants as the spin Hamiltonian. For a point dipole, converting coordinates through the hyperfine tensor must reproduce the direct geometrical shift tensor. For a central voxel of volume 2 Å³, `kpcs` receives density 1/2 and `chi_eff` receives an unnormalised density of 3. Recovering the prescribed tensor checks the inverse model’s mass and volume normalisation, not the absolute calibration of the shared `kpcs` model.
