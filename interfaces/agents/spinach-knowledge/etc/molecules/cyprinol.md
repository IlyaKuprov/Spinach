# etc/molecules/cyprinol.m

- MATLAB implementation: [etc/molecules/cyprinol.m](https://github.com/IlyaKuprov/Spinach/blob/main/etc/molecules/cyprinol.m)

## Call and returned model

`[sys,inter,bas] = cyprinol()` takes no inputs. It constructs a fixed 70-spin cyprinol model: 43 `1H` spins followed by 27 `13C` spins. It returns the isotope list and chemical shifts in `sys` and `inter`, a scalar-coupling array in `inter`, and methyl permutation-symmetry settings in `bas`. The source does not assign a coordinate array or proton–proton J-couplings (both are marked TODO).

## Parameter provenance and model limits

The source cites [10.1002/mrc.4782](https://doi.org/10.1002/mrc.4782) for isotropic chemical shifts and J couplings, then explicitly says values absent from that report were estimated by “tossing a twenty-sided coin.” Treat those missing-data values as placeholders, not validated physical estimates. The implementation uses repeated heuristic coupling constants (including 40, 3, and 0.3 in the C–C block and 150, 40, and 2 Hz in the C–H block); the source provides no calibration procedure. Each proton has one 150 Hz one-bond estimate, including C3–H3 at `inter.coupling.scalar{46,3}`. The [assignment table](https://www.acdlabs.com/blog/5-alpha-cyprinol/#table1) lists one shift for the C2 methylene. Spins 4 and 43 both use 1.64 ppm; a shared shift does not remove a proton.

Three proton triplets are declared as `S3` symmetry sets in `bas.sym_spins`: `H21a/H21b/H21c`, `H18a/H18b/H18c`, and `H19a/H19b/H19c`. These are the model's explicit permutation-symmetry instructions; they are not a claim that all sites in the molecule are equivalent under every experimental condition. For a richer test spin system, the source recommends `strychnine.m`.

Source: [cyprinol.m in Spinach](https://spindynamics.org/wiki/index.php?title=cyprinol.m); cited paper DOI: [10.1002/mrc.4782](https://doi.org/10.1002/mrc.4782).
