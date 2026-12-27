# etc/molecules/dac_reaction.m

- MATLAB implementation: [etc/molecules/dac_reaction.m](https://github.com/IlyaKuprov/Spinach/blob/main/etc/molecules/dac_reaction.m)

**Call:** `[sys, inter, bas, kin] = dac_reaction()`

**Inputs:** none. Run with Spinach available and the function's companion Gaussian log files reachable beside the source: the routine locates its own directory and reads `cyclopentadiene.log`, `acrylonitrile.log`, `norbornene_endo.log`, and `norbornene_exo.log`. Set `sys.magnet` in the caller before a field-dependent simulation; this builder does not set it.

## What it builds

The example merges five proton spin systems in this order: cyclopentadiene (spin indices 1–6), acrylonitrile (7–9), endo-norbornene carbonitrile (10–18), exo-norbornene carbonitrile (19–27), and acetonitrile (28–30, solvent). For the four Gaussian-derived species, `gparse` and `g2spinach` import calculated geometry and chemical-shift anisotropy, after which the code replaces isotropic shifts and scalar couplings with tabulated values. Some coupling signs are explicitly noted as missing in the source.

Acetonitrile is a spin-bearing, nonreacting solvent. The reacting-flow initial state excites only the other four species; absence of solvent signal in that example does not remove solvent spin physics from this shared input. Each of the five chemical parts has a unit reference concentration; callers supply their actual initial concentrations or spatial unit-coordinate fields.

## Outputs and settings

- `sys`, `inter`: merged Spinach system and interaction structures.
- `bas`: `formalism='sphten-liouv'`, `approximation='IK-2'`, `connectivity='scalar_couplings'`, `prox_level=1` on all five parts. Only acetonitrile has declared permutation symmetry: `bas.sym_group={{},{},{},{},{'S3'}}` and `bas.sym_spins={{},{},{},{},{[1 2 3]}}`. Symmetry spin labels are substance-local, so these are global spins 28–30. Proposed S2 permutations of global spins 5–6 and 25–26 are not enabled: their DFT Zeeman tensors are unequal, despite identical isotropic shifts. The full-tensor symmetry guard rejects both; imposing them would require changing the physical model.
- `kin`: two reactant-to-product matching records, both using reactant parts [1 2]. The matching tables use global spin indices, not the numbers in the proton labels. Diene spins 2–3 remain on the double bond and 5–6 stay together on the bridge. Acrylonitrile spins 7–8 remain on one carbon, respectively trans and cis to the methine proton 9. In the endo product (part 3) these last three spins arrive at 13, 12 and 14; in the exo product (part 4) they arrive at 21, 22 and 27. Each record has additive closure and an initial rate of zero; callers must set the two physical rates in `inter.chem.reactions` before `create`. The fourth output is an independent value copy of that pair: modifying `kin` does not update `inter`. Either set rates directly in `inter.chem.reactions`, or assign `inter.chem.reactions=kin` after modifying the returned records.

The spin-bearing molecules use secular Redfield relaxation and zero equilibrium. Correlation times, in part order, are 5, 20, 50, 50, and 1 ps. The additional T1/T2 term has rates 0 for spins 1–27 and 0.5 s⁻¹ for solvent spins 28–30. Acetonitrile retains labels H28–H30, isotropic shifts of 2 ppm, empty coordinates, and zero scalar couplings; it does not participate in either reaction. Part 3 and the first reaction are endo; part 4 and the second are exo.

**Source reference:** [Spinach Wiki: dac_reaction.m](https://spindynamics.org/wiki/index.php?title=dac_reaction.m).
