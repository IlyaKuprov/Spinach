# tests/kernel/test_gamma_groups.m

[Source](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_gamma_groups.m)

The registered test `kernel/gamma_groups` uses opposite quarter turns about z to send a single spin's x magnetisation to ±y. The two terminal overlaps cancel in one equally weighted group, but separate groups retain the intensity |tr(Sy†Sy)|². Opposite state-target pairs likewise do not interfere, and an imaginary overlap must retain its intensity when diagnostic plotting is enabled. Trajectory penalties are rejected.

With unequal drift weights the grouped fidelity is proportional to cos²(t a), where t is the pulse duration and a the z-control amplitude. The centred-difference gradient check budgets for the roundoff of the two fidelity evaluations divided by the increment and for the quadratic truncation error from the third derivative of this exact intensity.
