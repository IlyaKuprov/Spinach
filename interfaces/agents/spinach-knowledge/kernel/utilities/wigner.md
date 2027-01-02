# kernel/utilities/wigner.m

**Source:** [https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/wigner.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/wigner.m)

## Purpose

Computes Wigner D matrices for a given rank `l` and three Euler angles, following the definition (Brink & Satchler, Eq. 2.13):

```
D = expm(-1i*Lz*alp) * expm(-1i*Ly*bet) * expm(-1i*Lz*gam)
```

where the generic branch takes the `(2*l+1)`-dimensional angular-momentum generators from `pauli(2*l+1)`. The ZYZ convention is used for the Euler angles (see Brink and Satchler, Figures 1 and 2).

## Behaviour

- Syntax: `D = wigner(l, alp, bet, gam)`.
- The rank `l` may be a non-negative integer or half-integer.
- For `l == 1` and `l == 2`, the matrix elements are hard-coded explicitly for speed; the source comments note these run faster than a generic `expm` call.
- For all other ranks, the function obtains dimensionless spin-`l` angular momentum generators (Pauli matrices divided by two for `l = 1/2`) via `pauli(2*l+1)` and computes the matrix product of matrix exponentials directly.
- Input validation is performed by an internal `grumble` subfunction:
  - `l` must be a non-negative real scalar integer or half-integer, otherwise the function errors with `'l must be a non-negative real integer or half-integer.'`.
  - `alp`, `bet` and `gam` must be real scalars, otherwise the function errors with `'alp, bet and gam must be real scalars.'`.
- At fixed rank `l`, the row projection `m'` and column projection `m` both descend from `l` to `-l` in unit steps. For example, for `l = 2` the layout is:

```
[D( 2, 2)  ...  D( 2,-2)
   ...      ...    ...
 D(-2, 2)  ...  D(-2,-2)]
```

- The output is intended to be used as `y = D*x`, where `x` is a column vector of irreducible spherical tensor coefficients listed vertically in the order `T(2,2), T(2,1), T(2,0), T(2,-1), T(2,-2)` (for `l = 2`).

## Rotation conventions

The matrix describes an active rotation. With `S=pauli(mult)`, `U=expm(-1i*S.z*alp)*expm(-1i*S.y*bet)*expm(-1i*S.z*gam)`, `T=irr_sph_ten(mult,k)`, and `D=wigner(k,alp,bet,gam)`, the irreducible spherical tensor operators transform as

```
U*T{m}*U' = D(1,m)*T{1} + D(2,m)*T{2} + ... + D(2*k+1,m)*T{2*k+1}
```

where both indices run in the descending-projection order shared by `wigner` and `irr_sph_ten`. This is why the expansion coefficients of an operator in that basis transform as `y = D*x`. The opposite similarity `U'*T{m}*U` is the inverse rotation and takes `D'` in place of `D`.

Spherical components of a Cartesian vector transform with the complex conjugate matrix. For `v=[x;y;z]` with rank-1 components `t=[-(x+1i*y)/sqrt(2); z; (x-1i*y)/sqrt(2)]` and `D=wigner(1,alp,bet,gam)`, the components of the actively rotated vector `euler2dcm(alp,bet,gam)*v` are `conj(D)*t`, and those of `euler2dcm(alp,bet,gam)'*v` are `D.'*t`. `D*t` is the rule for expansion coefficients, not for spherical components.

## Inputs and outputs

| Name | Type | Description |
|------|------|-------------|
| `l` | scalar | Rank of the Wigner matrix; may be half-integer. Must be a non-negative real integer or half-integer. |
| `alp` | scalar | Euler angle, radians. Must be a real scalar. |
| `bet` | scalar | Euler angle, radians. Must be a real scalar. |
| `gam` | scalar | Euler angle, radians. Must be a real scalar. |
| `D` | matrix | Wigner D matrix of size `(2l+1) x (2l+1)`, with rows and columns ordered by descending magnetic quantum number. |

## References

- Brink, D. M. and Satchler, G. R., *Angular Momentum*, Eq. 2.13 and Figures 1 and 2 (cited in the source header for the definition and the ZYZ Euler angle convention).
- Spinach Wiki page for `wigner.m`: [https://spindynamics.org/wiki/index.php?title=wigner.m](https://spindynamics.org/wiki/index.php?title=wigner.m)
