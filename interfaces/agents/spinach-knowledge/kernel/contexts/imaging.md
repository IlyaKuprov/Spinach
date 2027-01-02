# kernel/contexts/imaging.m

- Signature: `answer=imaging(spin_system,pulse_sequence,parameters)`
- Source: [kernel/contexts/imaging.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/contexts/imaging.m)
- Wiki: [Imaging.m](https://spindynamics.org/wiki/index.php?title=Imaging.m)

## Contract

Relaxation is assembled only from caller-supplied phantom operators and weights. The caller must include any required magnetisation flux in those operators; imaging does not add or construct it. When constructing them with `relaxation`, select `'flux'` in `inter.relaxation` and supply `inter.flux_rate` and `inter.flux_type`.

`imaging` builds spin Hamiltonian and kinetic operators, voxel-dependent relaxation, spatial gradient operators, and the spatial diffusion/flow generator. It passes `H`, `R`, `K`, `G`, and `F` to `pulse_sequence(spin_system,parameters,H,R,K,G,F)`; the context output is whatever that sequence returns. The context applies the `nmr` assumption and channel-frequency offsets.

The spin-space dimension is `spn_dim=spin_system.bas.offsets(end)`; the spatial dimension is `spc_dim=prod(parameters.npts)`; the combined state-space dimension is their product. Spatial arrays are ordered as [X Y Z], while the direct-product factor order is Z, then Y, then X, then Spin. The corresponding vector is the column-wise vectorisation of a 3D [X Y Z] array with a spin-state component at each voxel. `parameters.spc_dim` and `parameters.spn_dim` are passed to the sequence.

For `parameters.needs={'ddf'}`, the context returns the total numerical Hamiltonian as the positional operand `H(time,rho)`; the sequence evaluates it at the nonlinear integrator's stages. The field shape, frames and reference are specified independently of the receiver. Without that request the context passes its ordinary static `H`.

## Grid, transport, and units

For masked diffusion use `parameters.deriv={'faces','reflecting'}` or `parameters.deriv={'faces','periodic'}` to select the box boundary independently of any magnetic boundary condition. Supply a logical `parameters.mask` of size `parameters.npts` with true entries for permeable voxels. Singleton axes are allowed. Omit flow and tensor fields. Supply nonnegative isotropic diffusivity in `parameters.diff` as a scalar or a row with one value per substance; `v2fplanck` assembles the spin–space generator supplied to the sequence.

`parameters.dims` gives box lengths in metres and `parameters.npts` gives point counts along the axes. The flow fields `u`, `v`, and `w` are X-, Y-, and Z-velocity components at each sample point, in m/s. For spatially uniform diffusion, `parameters.diff` is a diffusion coefficient or 3-by-3 tensor in m^2/s. For voxel-dependent diffusion, the source documents Cartesian tensor-component fields from `dxx` through `dzz`, specified at each voxel.

The unmasked derivative choices are `parameters.deriv={'fourier'}` for Fourier differentiation, or `parameters.deriv={'period',n}` for n-point central finite differences with periodic boundary conditions.

Imaging gradients sample voxel centres at spacing `dims./npts`, matching transport. A singleton axis contributes zero. Remove any `(N-1)/N` correction from custom sequences: the context accounts for cell spacing before gradient rotation. Standalone `g2fplanck` retains endpoint sampling unless `parameters.cell_centres=true`.

With Fourier derivatives and `sys.enable={'polyadic'}`, the spatial generator `F` contains implicit FFT actions. The pulse sequence must use exponential-action propagation; `full(F)` and `inflate(F)` cannot materialise those cores. Disable polyadics before calling `imaging` when the sequence requires explicit spatial matrices or propagators. Finite-difference polyadics retain materialisable numeric cores.

## Spin operators and phantoms

The Hamiltonian and kinetics are shared across voxels. Relaxation is assembled from paired cell arrays `rlx_ph` and `rlx_op`: each `rlx_ph` entry is a spatial phantom with the same dimensions as the voxel grid, and the matching `rlx_op` entry is a spin relaxation superoperator. Initial states are assembled from `rho0_ph` and `rho0_st`; receiver/detection states are assembled from `coil_ph` and `coil_st`. Pair `state` preparations with `coil_state` observables so that substance weights enter only once. Each phantom has the grid dimensions, and each paired state/operator is a spin-space object. The source requires the phantom and paired-state/operator lists to have matching lengths. A user-supplied `rho0` or `coil` can be used instead of building that object from phantoms.

## Example from the source documentation

See `ddf_barros_water.m` for both masked boundary choices. The `{'period',n}` scheme ignores the mask even when the box is periodic.

The compiled terminal offset is the spin dimension across all substances; phantom spin operators and states must use that direct-sum ordering.

Imaging rejects active compiled symmetry projectors. A declared symmetry group disabled through `sys.disable` leaves identity projectors and is accepted, just as an undeclared group is.

## State-dependent chemistry boundary

This context rejects a function handle returned by `kinetics` with `Spinach:imaging:stateDependentKinetics`. In Liouville space, a custom sequence outside this context can use `1i*K(t,rho)` as the kinetics contribution to the generator for `step` or `iserstep` with multi-reactant or callback-rate reactions; see `examples/kinetics/nonlinear/bimolecular_closures.m` and `examples/microfluidics/reacting_flow_nmr.m`. Constant matrix kinetics remain supported.
