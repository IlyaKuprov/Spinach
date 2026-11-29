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

With a finite-volume mask, `parameters.deriv` selects reflecting or periodic box faces, independently of any magnetic boundary condition. The three grid counts may include singleton axes. Pass scalar or per-substance diffusivities through `parameters.diff`; `v2fplanck` assembles the spin–space generator supplied to the sequence.

`parameters.dims` gives box lengths in metres and `parameters.npts` gives point counts along the axes. The flow fields `u`, `v`, and `w` are X-, Y-, and Z-velocity components at each sample point, in m/s. For spatially uniform diffusion, `parameters.diff` is a diffusion coefficient or 3-by-3 tensor in m^2/s. For voxel-dependent diffusion, the source documents Cartesian tensor-component fields from `dxx` through `dzz`, specified at each voxel.

The documented derivative choices are `parameters.deriv={'fourier'}` for Fourier differentiation, or `parameters.deriv={'period',n}` for n-point central finite differences with periodic boundary conditions.

With Fourier derivatives and `sys.enable={'polyadic'}`, the spatial generator `F` contains implicit FFT actions. The pulse sequence must use exponential-action propagation; `full(F)` and `inflate(F)` cannot materialise those cores. Disable polyadics before calling `imaging` when the sequence requires explicit spatial matrices or propagators. Finite-difference polyadics retain materialisable numeric cores.

## Spin operators and phantoms

The Hamiltonian and kinetics are shared across voxels. Relaxation is assembled from paired cell arrays `rlx_ph` and `rlx_op`: each `rlx_ph` entry is a spatial phantom with the same dimensions as the voxel grid, and the matching `rlx_op` entry is a spin relaxation superoperator. Initial states are assembled from `rho0_ph` and `rho0_st`; receiver/detection states are assembled from `coil_ph` and `coil_st`. Each phantom has the grid dimensions, and each paired state/operator is a spin-space object. The source requires the phantom and paired-state/operator lists to have matching lengths. A user-supplied `rho0` or `coil` can be used instead of building that object from phantoms.

## Example from the source documentation

For example, choose `parameters.deriv={'fourier'}` or `parameters.deriv={'period',n}` according to the requested spatial derivative scheme; the source gives these selector forms but no complete numerical imaging setup.

The compiled terminal offset is the spin dimension across all substances; phantom spin operators and states must use that direct-sum ordering.

Imaging rejects active compiled symmetry projectors. A declared symmetry group disabled through `sys.disable` leaves identity projectors and is accepted, just as an undeclared group is.

## State-dependent chemistry boundary

This context rejects a function handle returned by `kinetics` with `Spinach:imaging:stateDependentKinetics`. Multi-reactant or callback-rate reaction records require a custom pulse sequence using `step`/`iserstep`, rather than static context assembly; see `examples/kinetics/nonlinear/bimolecular_closures.m` and `examples/microfluidics/reacting_flow_nmr.m`. Constant matrix kinetics remain supported.
