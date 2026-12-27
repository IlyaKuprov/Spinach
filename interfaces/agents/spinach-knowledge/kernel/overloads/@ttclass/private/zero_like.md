# Exact tensor-train zeros

The private helper `zero_like(A)` preserves both physical dimensions at every site, independently of the bond ranks and number of buffered terms. A zero coefficient makes the product of rectangular diagonal factors exactly zero with no truncation error. Unlike an identity operator, this representation also exists for vectors and rectangular maps.
