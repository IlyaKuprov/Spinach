# kernel/contexts/device.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/contexts/device.m) · [Spin Dynamics Wiki: device.m](https://spindynamics.org/wiki/index.php?title=device.m)

## Contract

`answer=device(spin_system,pulse_sequence,parameters,assumptions)` constructs the Hamiltonian, relaxation operator, and kinetic operator for a spin-boson device, then passes them to the supplied pulse-sequence function handle. The system must contain at least one bosonic mode; the spin subsystem is evaluated at one fixed orientation, while bosonic terms are not rotated.

## Degrees of freedom and dimensions

Let `D=size(H,1)` for the Hamiltonian assembled in the system's composite spin-boson basis. The context sets `parameters.spn_dim=D` and `parameters.spc_dim=1`; there is no spatial-orientation grid in this context. It calls the sequence with `spin_system`, `parameters`, `H`, `R`, and `K`, and returns whatever the sequence returns, so the final output shape is sequence-specific.

The orientation is `parameters.orientation`, a real three-element vector of active ZYZ Euler angles in radians for the spin subsystem only. Its default is `[0 0 0]`. The context evaluates `H=I+orientation(Q,parameters.orientation)` and Hermitian-symmetrises the result; it also constructs relaxation at that orientation and obtains kinetics for the complete system.

## Modes, channels, and units

The system includes spin and bosonic particles. The context accepts spin-channel species only for spin particles; the source example is `parameters.spins={'E'}`, and this field may be omitted when no spin channels are needed. Spin transmitter offsets in `parameters.offset` are in Hz and follow the transmitter sign convention.

`parameters.mode_offset` supplies one detuning in Hz per bosonic mode, in declaration order. For mode `n`, the context subtracts `2*pi*mode_offset(n)*N_n` from `H`, where `N_n` is that mode's number operator; a positive detuning therefore lowers the mode frequency. The default mode offsets are zero. The context's orientation and offsets have these explicit units; other Hamiltonian terms retain the units and operator basis supplied by Spinach's system and Hamiltonian construction.

`assumptions` must select one of `'labframe'`, `'cavity'`, or `'spin-phonon'`; the context applies it through `assume.m` before constructing operators. `parameters.rframes` requests rotating frames for spin species without rotating bosonic terms. Use `parameters.rframes={{'E',2}}` only with `'labframe'`. All spins under `'cavity'` and electrons under `'spin-phonon'` are already in rotating frames. `parameters.decouple` selects spin decoupling and defaults to empty.

Decoupling applies to both the generators and the initial state, whether supplied by the caller or computed at equilibrium.

## Optional equilibrium state and formalism

Put `'rho_eq'` in `parameters.needs` to initialise `parameters.rho0` with the Gibbs state of the represented laboratory-frame Hamiltonian before detuning. For a mode with a declared carrier the Gibbs energy uses the carrier plus the input detuning, even when the sequence evolves in the cavity frame. Specify a nonzero `inter.temperature` in kelvin. Any requested decoupling is applied afterwards. Bose-Einstein populations apply in the limit of uncoupled harmonic modes with negligible truncation. Dissipative bosonic modes require a Liouville-space formalism. Coherent simulations may also use `zeeman-hilb`, as stated in the source header.

## Source-supported example

A spin-channel list may be `{'E'}`. For a system with multiple modes, provide one `mode_offset` value for each mode in its declaration order; use zero values for no mode detuning. These examples specify parameter structure, not a calculated device response.

## State-dependent chemistry boundary

This context rejects a function handle returned by `kinetics` with `Spinach:device:stateDependentKinetics`. In `zeeman-hilb`, even fixed exchange gives a callback returning the density matrix derivative. A custom sequence outside this context must integrate that derivative, not pass it as a generator to `step` or `iserstep`. In Liouville space, a custom sequence outside this context can use `1i*K(t,rho)` as the kinetics contribution to the generator for `step` or `iserstep` with multi-reactant or callback-rate reactions; see `examples/kinetics/nonlinear/bimolecular_closures.m` and `examples/microfluidics/reacting_flow_nmr.m`. Constant matrix kinetics remain supported.
