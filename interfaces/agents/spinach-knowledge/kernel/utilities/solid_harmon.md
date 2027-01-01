# kernel/utilities/solid_harmon.m

[Source](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/solid_harmon.m) · `R=solid_harmon(l,m,xyz)`

For each row of the real N-by-3 displacement array, return the complex regular solid harmonic of non-negative integer degree `l` and integer order `-l <= m <= l`. The N-by-1 column equals `r^l Y_l^m` in the phase and normalisation of `spher_harmon`. Coordinates carry the caller's length unit; the result carries that unit to power `l`.

The normalised sectoral terms are powers of x+iy. The associated Legendre recurrence, multiplied through by the matching power of radius, uses z and the squared radius instead of polar angles. Negative orders follow by conjugation and the order parity. The origin gives `1/sqrt(4*pi)` for degree zero and zero otherwise.
