# kernel/average.m

Canonical implementation: [kernel/average.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/average.m)

- Signature: `H=average(spin_system,Hp,H0,Hm,omega,theory)`

## Contract

The three Hamiltonian components are numeric matrices, each must be a matrix and all three must have the same dimensions. The routine does not check their dimensions against `spin_system`; its validator also does not explicitly require square matrices. `omega` must be a finite, non-zero real scalar, in radians per second. The diagnostics display `omega/(2*pi)` in Hz. The source does not state the unit convention for `Hp`, `H0`, or `Hm`. `theory` is a character string naming one of the choices below. The result is assembled from these same-size operators; `spin_system` is used for reports and tolerances.

## Theory choices

- `ah_first_order`, `ah_second_order`, and `ah_third_order`: Waugh average-Hamiltonian expressions through the named order. For a unit circular drive with `Hp=[0 1;0 0]`, `Hm=Hp'`, and zero static term, the diagonal shift is `(1/omega-3/omega^3)*diag([1 -1])` through third order.
- `kb_first_order`, `kb_second_order`, and `kb_third_order`: Krylov-Bogolyubov expressions through the named order; the source documents these options for DNP experiments. For example, first order is `H=H0+(Hp*Hm-Hm*Hp)/omega`. At second order the source adds `H2=-(Hp*(Hm*H0-H0*Hm)+Hm*(Hp*H0-H0*Hp))/omega^2`. For a spin half with zero static term and circular modulation `Hp=g*L-`, `Hm=g*L+` (commutator superoperators, real `g`), the third-order shift on the raising coherence is `-2*g^2/omega+2*g^4/omega^3`.
- `matrix_log`: expensive numerical time ordering over the signed period `2*pi/omega` by fourth-order Lie quadrature, followed by dense `logm`. Starting at 16 intervals, the mesh doubles until consecutive propagators agree in relative 1-norm to `max(prop_chop,nslices*eps)`. Slice chopping is disabled to avoid accumulating truncation errors. This tests the period map, not the conditioning of the logarithm. Away from the negative real axis, principal quasienergies are folded modulo `abs(omega)`, without phase unwrapping. This is not one of the truncated AH/KB options.

Unknown theory strings raise an error. The routine reports input/operator 1-norms, the frequency in Hz, and output dimension, nonzero count, density, 1-norm, and sparsity.

## Parameters / output

- `spin_system` - Spinach structure supplying reporting settings and numerical tolerances.
- `Hp`, `H0`, `Hm` - equal-size numeric matrix components at frequencies `+omega`, zero, and `-omega` in the rotating frame.
- `omega` - rotating-frame angular frequency in rad/s; it must be finite, real, scalar, and non-zero.
- `theory` - one of the six named AH/KB orders or `matrix_log`.
- `H` - the assembled average Hamiltonian.

## References

Krylov-Bogolyubov averaging for DNP systems is described in:

- [10.1039/C2CP23233B](http://dx.doi.org/10.1039/C2CP23233B)
- [10.1007/s00723-012-0367-0](http://dx.doi.org/10.1007/s00723-012-0367-0)

[Spin Dynamics Wiki: average.m](https://spindynamics.org/wiki/index.php?title=average.m)
