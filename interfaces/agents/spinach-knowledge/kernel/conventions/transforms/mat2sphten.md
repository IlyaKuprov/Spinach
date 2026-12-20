# kernel/conventions/transforms/mat2sphten.m

Source implementation: https://github.com/IlyaKuprov/Spinach/blob/main/kernel/conventions/transforms/mat2sphten.m
Spinach Wiki: [mat2sphten.m](https://spindynamics.org/wiki/index.php?title=mat2sphten.m)
Reference: Len Mueller, Equation (22), [DOI: 10.1002/cmr.a.20224](https://doi.org/10.1002/cmr.a.20224).

## Purpose and convention

Converts a real 3x3 interaction matrix into spatial spherical components in decreasing q order within each rank, following Equation (22) of Len Mueller. No coordinate rotation is applied. For a symmetric traceless single-spin quadratic interaction, the rank-2 components directly multiply the corresponding operators from [irr_sph_ten.m](../../operators/irr_sph_ten.md). This identification does not generally hold for ranks 0 and 1.

## Syntax

```matlab
[rank0,rank1,rank2]=mat2sphten(M)
```

## Input

- `M` is a real numeric 3x3 interaction matrix. An empty input is replaced by `zeros(3)` before validation, so it produces zero coefficients. Nonempty inputs must be exactly 3x3.

## Outputs

- `rank0` is the isotropic component `trace(M)/3`.
- `rank1` is a 3x1 column for the antisymmetric part (q = 1, 0, −1).
- `rank2` is a 5x1 column for the symmetric traceless part (q = 2, 1, 0, −1, −2).

For input elements M(i,j), the components are computed as:

- `rank1(1)=-(1/2)*(M(3,1)-M(1,3)-1i*(M(3,2)-M(2,3)))`
- `rank1(2)=+(1i/sqrt(2))*(M(1,2)-M(2,1))`
- `rank1(3)=-(1/2)*(M(3,1)-M(1,3)+1i*(M(3,2)-M(2,3)))`
- `rank2(1)=+(1/2)*(M(1,1)-M(2,2)-1i*(M(1,2)+M(2,1)))`
- `rank2(2)=-(1/2)*(M(1,3)+M(3,1)-1i*(M(2,3)+M(3,2)))`
- `rank2(3)=+(1/sqrt(6))*(2*M(3,3)-M(1,1)-M(2,2))`
- `rank2(4)=+(1/2)*(M(1,3)+M(3,1)+1i*(M(2,3)+M(3,2)))`
- `rank2(5)=+(1/2)*(M(1,1)-M(2,2)+1i*(M(1,2)+M(2,1)))`

The components are linear combinations of the supplied matrix entries; the output coefficients may be complex even though `M` must be real.
