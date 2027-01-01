# kernel/thermalize.m

- Signature: `R=thermalize(spin_system,R,HLSPS,T,rho_eq,method)`

## Purpose and methods

Modifies a relaxation superoperator `R` to drive a chosen stationary state. The two accepted methods modify `R` differently:

- `method='IME'`: requires a nonempty numeric column `rho_eq` and a Liouville-space formalism. The correction is applied independently within each substance block: `R_n=R_n-(R_n*rho_eq_n)*U_n'`. In `sphten-liouv`, `U_n` selects that block’s first coordinate; in `zeeman-liouv`, it is the vectorised local identity. The supplied target blocks are unweighted unit-concentration shapes, requested from `equilibrium` with a copy whose `chem.concs` entries are all one. Acting on a concentration-weighted state therefore supplies the target concentration through its unit coordinate, not twice. No concentration division or dynamic block renormalisation occurs. A block whose trace differs from one by more than the target tolerance is rejected with `Spinach:thermalize:targetConcentration`. This preserves the direct-sum structure rather than connecting different unit coordinates. Nonzero cross-substance blocks of `R` are unsupported and raise `Spinach:thermalize:crossSubstanceRelaxation` before correction, even if they annihilate the unit state.
- `method='dibari'`: requires a nonempty square lab-frame left multiplication superoperator `HLSPS(X)=Hlab*X` in rad/s and positive real scalar temperature `T` in kelvin. With `beta=spin_system.tols.hbar/(spin_system.tols.kbol*T)`, the update is `R=R*propagator(spin_system,HLSPS,1i*beta)`. This branch uses the lab-frame Hamiltonian supplied by the caller. The one-sided product `exp(beta*Hlab)*rho` is proportional to the identity at Gibbs equilibrium, but need not be Hermitian away from it. For example, with `beta*Hlab=diag([log(2),-log(2)])`, `rho=ones(2)/2`, and isotropic damping `R(X)=-X+eye(2)*trace(X)/2`, the upper and lower off-diagonal derivatives are -1 and -1/4. Restrict this method to dynamics that keep the state commuting with the supplied lab-frame Hamiltonian. For coherences under this damping model, use IME with the Gibbs target: both derivatives are then -1/2.

## Hilbert matrix IME

In `zeeman-hilb`, IME accepts a numeric relaxation map on the direct sum of vectorised local matrices, with dimension `sum(D_n^2)`, and a block-diagonal target matrix with unit trace in every block. The same Zeeman-Liouville IME correction is applied, and the returned handle `R(t,rho)` evaluates the block-diagonal matrix derivative through `hilb_action`. It is a matrix RHS, not a Hamiltonian or a `step` generator. This explicit-map interface does not alter the stock Hilbert `relaxation` constructor or its theory restrictions. Invalid map dimensions and non-block-diagonal targets have named rejections; unit target traces and cross-substance relaxation are checked by the shared Liouville path.

## Input checks

The bare relaxation superoperator `R` should be symmetric and negative semidefinite, with the identity in its kernel. It must be numeric and square. Each Liouville guard block is a unit-length identity direction, independent of concentration and Hilbert dimension. In Zeeman coordinates this is `vec(I)/sqrt(d)`, not the unit-trace state `vec(I)/d`. IME target validation uses `chem_concs` to read physical traces. The absolute tolerance at unit trace is the larger of `1e-10` and the target precision’s spacing at one times the number of Hilbert space levels summed in the trace. Before either method, `R` is rejected as already thermalised when `norm(R*unit,2)>1e-10`, unless finite precision explains the whole leak. That requires two things. First, `R*unit` and `R'*unit` must agree to `1e-10`: entrywise rounding keeps a symmetric bare map symmetric, while a thermal source appears on one side only. Second, no element of `R*unit` may exceed half of `tols.rlx_zero`, the rounding step of `relaxation`, times the 1-norm of `unit`, plus the round-off of the matrix-vector product, which grows with the relaxation rates. For `dibari`, a nonzero `HLSPS` with `norm(HLSPS*unit,2)<1e-8` is rejected as apparently a commutation superoperator. The source checks these conditions and returns the modified operator; it does not calculate `rho_eq` in the IME branch.

## References

- [MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/thermalize.m)
- [Spinach Wiki](https://spindynamics.org/wiki/index.php?title=thermalize.m)

Wavefunction thermalisation is explicitly rejected before constructing any unit state, with `Spinach:thermalize:wavefunction`.
