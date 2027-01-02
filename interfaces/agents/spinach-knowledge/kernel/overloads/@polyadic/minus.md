# kernel/overloads/@polyadic/minus.m

Source: [kernel/overloads/@polyadic/minus.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/overloads/@polyadic/minus.m) · [Spin Dynamics Wiki](https://spindynamics.org/wiki/index.php?title=polyadic/minus.m)

`polyadic` storage keeps a sum of unopened Kronecker products: each outer `cores` cell is one additive term, and its inner cells are that term's matrix factors. For example, `cores={{A,B,C},{D,E}}` represents `A kron B kron C + D kron E`. `prefix` and `suffix` hold matrix actions on the left and right.

## Behaviour

A numeric scalar on either side acts on every matrix entry, including for rectangular matrices with buffered left or right actions. For a scalar on the left, computing `-(b-a)` buffers the constant before negating the result. Negating a single sparse core first could unwrap it and leave MATLAB to form a dense difference.

Otherwise subtraction adds the negated right operand. Polyadic scaling acts on a small factor in each term. Addition requires equal dimensions for non-scalar operands and does not conjugate either operand. Simplification may unwrap a single remaining matrix factor.
