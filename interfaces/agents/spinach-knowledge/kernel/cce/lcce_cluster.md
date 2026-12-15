# Conditional proton-cluster trace

`kernel/cce/lcce_cluster.m` uses only the two electron-Sz branches:
the bath generator has an IzIz diagonal and magnetisation-conserving
flip-flops of amplitude −Dzz/4; switching branch flips the longitudinal
hyperfine field. An isolated pair uses the analytical flip-flop result.
For larger clusters, global spin inversion gives equal real traces in
opposite magnetisation sectors. Only one of each such pair, and the zero
sector when present, needs diagonalisation once per branch for the whole
time grid. Fully polarised sectors have no echo loss and are skipped.

One Hahn cell is the product of the two conditional half-interval
propagators. They are complex symmetric here, so the reversed cell is the
**transpose**, not the adjoint. Alternating the two cells yields both
Carr–Purcell paths. Unitarity converts their real overlap into one minus
their squared Frobenius difference divided by twice the full Hilbert
dimension; this avoids subtracting two almost equal trace contributions
when computing weak modulation.
