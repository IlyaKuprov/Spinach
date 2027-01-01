# kernel/overloads/@polyadic/plus.m

Source: [kernel/overloads/@polyadic/plus.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/overloads/@polyadic/plus.m) · [Spin Dynamics Wiki](https://spindynamics.org/wiki/index.php?title=polyadic/plus.m)

A `polyadic` stores each additive term as an unopened Kronecker product: an outer `cores` entry is a term, and its inner cells are its matrix factors. Thus `cores={{A,B},{C}}` represents `A kron B + C`. `prefix` and `suffix` hold left- and right-side matrix actions.

## Behaviour and dimensions

A numeric scalar shifts every entry of the represented matrix, not just its diagonal. The constant term is a Kronecker product of columns of ones, the scalar, and rows of ones. Their lengths factor the final row and column dimensions, so the shift is outside any prefix or suffix and never needs a dense constant matrix. The row factors act first in a matrix-vector product, summing the input before the column factors replicate the result.

Non-scalar operands must have equal matrix dimensions; there is no general array broadcasting. Zero stored-factor counts allow the other operand to be simplified directly. Otherwise the sum is buffered:

- Numeric matrix plus polyadic: when the polyadic has no prefix or suffix, append the numeric matrix as a one-factor term; with buffered actions, construct two one-factor terms for the operands.
- Polyadic plus numeric matrix: symmetric handling, testing the polyadic operand's prefix and suffix.
- Two polyadics with no prefix or suffix: concatenate their core-term lists, preserving the sum as separate Kronecker terms. If either has buffered actions, wrap the two operands as separate one-factor terms.

Simplification can unwrap a single remaining factor or combine adjacent identity factors. Repeated addition grows the term list and can make later operations slower. No conjugation is involved.

## Inputs and output

- `a` and `b`: operands accepted through MATLAB dispatch as numeric matrices/scalars and/or polyadic objects; the method's branches access polyadic fields when an operand is a polyadic.
- `c`: simplified sum, with the common matrix dimensions when both operands are non-scalar; simplification may unwrap a trivial one-term, buffer-free polyadic to its underlying matrix.
