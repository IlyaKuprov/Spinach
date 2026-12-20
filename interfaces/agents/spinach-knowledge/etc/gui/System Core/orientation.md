# etc/gui/System Core/orientation.cpp

[Implementation](https://github.com/IlyaKuprov/Spinach/blob/main/etc/gui/System%20Core/orientation.cpp)

Orientation converts among a direction-cosine matrix, Euler angles, an angle and axis, and a quaternion. The Euler-to-quaternion code constructs rotations about z, y and z from alpha, beta and gamma and multiplies them as q_gamma q_beta q_alpha. The internal trigonometric calculations take radians; the dialog's degree fields must be converted at the UI boundary.

For `R = Rz(g) Ry(b) Rz(a)` with 0 < b < π, quaternion-to-Euler conversion stores `(g, b, a)` in the fields `(alpha, beta, gamma)`, up to angle wrapping. To reconstruct the rotation, pass the extracted fields in the order `(gamma, beta, alpha)`. The Euler input handler in `OrientationDialog` already makes this exchange; do not repeat it.

For a rotation round trip compare matrices acting on all three basis vectors, not literal angle triples or quaternion components. Euler triples need not be unique, and q and -q describe the same rotation. Use a non-axial, non-diagonal test matrix to distinguish a transpose or reversed composition from a physically equivalent parametrisation.
