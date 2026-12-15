# Inverse rotation in Euler angles regression

The `kernel/euler_inv` test checks two unrelated ZYZ rotations: the rotation matrix of the returned angles multiplied by the original matrix must be the identity, applying the function twice must return the input exactly, and an array without three columns must be rejected.
