# examples/microfluidics/reacting_flow_nmr.m

## Coupled model

The chip geometry, crop and viewing limits are in metres. The supplied flow field is in m/s. The SI dataset preserves the original numerical model, not the inconsistent unit labels of the old export.

A spatial Diels–Alder reaction model on imported COMSOL mesh and velocity data couples advection-diffusion-reaction transport to proton NMR detection. The mesh crop is x=`[0.2868, 0.2875]` and y=`[0.5760, 0.5790]`, with listed mesh indices inactivated. The reaction records set the endo/exo channel rates to 2.0 and 1.0 L/(mol*s), respectively (the original numerical product assignments are preserved). The transport generator `flow_gen` takes the diffusion coefficient separately as `parameters.diff=1e-13` m²/s. The initial field places 0.50 and 0.25 in reactant components at cells 1240 and 1246; their units are not given. Chemistry uses 501 steps of 20 seconds, while cellwise concentrations are interpolated with `makima` for spin evolution. Both stages use the kernel `kinetics` path. Removing all spins with `kill_spin` gives five concentration-only blocks for the first stage; `chem_concs` reads the propagated voxel populations. The frozen-rate stepping workflow is retained, but the kernel shares product unit arrival equally between reactants instead of assigning it entirely to one. Equal instantaneous mass-action derivatives therefore do not imply equal finite frozen steps: `test_cwdm_spatial` demonstrates this difference on a two-cell model. Full-chip history equivalence has not been established. The full spin-stage handle reads the prescribed concentrations from voxel unit coordinates and uses additive closure. Solvent retains three protons and T1/T2 relaxation but is unexcited and contributes no signal; its initial spatial population remains zero as in the original example.

The spin system uses `sys.magnet=14.1` (the file does not annotate a field unit) and a rectangular coil-selection mask defined by `0.2870<x<0.2873` and `0.5770<y<0.5775`. Proton acquisition parameters are offset 2328, sweep 3500, and 1024 steps; the file does not state units for offset or sweep, and sets the sampling interval to `1/sweep`. Unweighted `coil_state` vectors supply detection and longitudinal reference shapes; the propagated state also carries each voxel’s unit populations. It applies a `pi/2` excitation and advances the transport-, relaxation-, and concentration-dependent spin evolution with `step` using left/right interval generators.

## Observable

The binary strip mask sets the local flip angle, whereas the receiver multiplies that mask by the Voronoi cell areas to integrate magnetisation density.

Acquisitions begin at every 25th chemistry-grid index (21 sampled starts, from 0 through 10,000 seconds). Each FID is apodised, zero-filled to 16384 points, Fourier transformed, and displayed as a real-intensity waterfall against time (seconds) and chemical shift (ppm); intensity is labelled a.u. The source header estimates days and says GPU execution is much faster; this is not a benchmark. The script defaults to `sys.enable={'greedy'}`; GPU transfers are conditional on `gpu` being enabled.

## Source

https://github.com/IlyaKuprov/Spinach/blob/main/examples/microfluidics/reacting_flow_nmr.m

Detection and reference operator vectors use the three-argument unweighted `coil_state` primitive.
