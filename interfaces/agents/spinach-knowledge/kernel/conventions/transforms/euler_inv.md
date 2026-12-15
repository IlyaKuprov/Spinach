# kernel/conventions/transforms/euler_inv.m

**MATLAB source:** [kernel/conventions/transforms/euler_inv.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/conventions/transforms/euler_inv.m)
**Spinach Wiki:** [euler_inv.m](https://spindynamics.org/wiki/index.php?title=euler_inv.m)

## Purpose and convention

Returns the ZYZ Euler angles of the inverse rotation: `[alpha beta gamma]` becomes `[-gamma -beta -alpha]`, because the inverse of `euler2dcm(alpha,beta,gamma)` is `euler2dcm(-gamma,-beta,-alpha)`. The same operation converts between passive and active Euler angle conventions, for example when interaction tensors or crystallite orientations tabulated as passive principal axis frame angles are entered into Spinach, which uses active rotations.

## Inputs and output

Signature: `angles=euler_inv(angles)`

- `angles` is a real finite array with three columns; each row holds one rotation in radians.
- The output has the same size and holds the inverse rotations row by row.

No wrapping or canonical representative is chosen; applying the function twice returns the input exactly.
