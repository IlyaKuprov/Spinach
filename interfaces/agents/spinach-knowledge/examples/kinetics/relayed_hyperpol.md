# examples/kinetics/relayed_hyperpol.m

Source: https://github.com/IlyaKuprov/Spinach/blob/main/examples/kinetics/relayed_hyperpol.m

- Signature: `relayed_hyperpol()`
- Source citation: Christopher Pötzl, Figure S7, https://doi.org/10.1016/j.jmr.2024.107727

## Model and exchange

This model follows relayed NOE from hyperpolarised water to an ALA-GLY dipeptide. It contains 30 1H spins: ten peptide protons with coordinates (four marked labile and six aliphatic) and 20 water protons with empty coordinates. The missing water coordinates intentionally remove direct intermolecular cross-relaxation in this model. The ten peptide shifts are [8.45, 8.45, 8.45, 8.11, 3.73, 0.99, 0.99, 0.99, 3.99, 3.32] ppm; water shifts are 4.5 ppm. All 30 spins belong to a single substance at unit concentration. The two reciprocal blocks of `inter.flux_rate` link spins 1–4 to spins 11–20: 40 pairs, each with a rate of 20 s⁻¹ in each direction. Only the explicit `'flux'` selection activates this intermolecular magnetisation transfer.

At 16.4 T and 298 K, the source selects `inter.relaxation={'redfield','t1_t2','flux'}`, Dibari equilibrium, secular retention, and a correlation time of 1.2e-10 s. Retention and thermalisation apply to the ordinary relaxation contribution, not to the separately added flux. Peptide R1/R2 entries are zero and water entries are 0.1 Hz. The single `sphten-liouv` basis uses IK-1 with full-tensor connectivity, proximity level 3, and interaction level 1. It includes single-spin orders for water and up to three-spin orders for the peptide. No chemical reactions are specified, so `kinetics` returns zero in `L=H+1i*R+1i*K`. The flux enters `R` once, after thermalisation.

## Preparation, evolution, and output

Starting from isotropic equilibrium, the script replaces the `Lz` component only for the ten exchange-coupled water protons (spins 11–20) with `2*Wz`. At unit concentration, each spin-half `Lz` coil has squared norm 1/4, so this gives unit longitudinal polarisation per selected proton. The other ten water protons (21–30) retain equilibrium populations and have no flux links. Unweighted `coil_state` vectors prepare the water projection and detect the aliphatic methyl protons 6-8 and H-alpha proton 5, followed by multichannel `evolution` with dt=0.125 s and 128 steps (16 s total). The plot shows the real CH3 and H-alpha magnetisation traces in arbitrary units.
