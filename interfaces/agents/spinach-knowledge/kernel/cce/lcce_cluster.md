# Conditional proton-cluster trace

`kernel/cce/lcce_cluster.m` uses only the two electron-Sz branches:
the bath generator has an IzIz diagonal and magnetisation-conserving
flip-flops of amplitude −Dzz/4; switching branch flips the longitudinal
hyperfine field. Each total-proton-Iz sector is diagonalised just once per
branch for a complete time grid. Global spin inversion pairs the nonzero
opposite magnetisation sectors with equal real traces. Fully polarised
sectors have no echo loss.

One Hahn cell is the product of the two conditional half-interval
propagators. They are complex symmetric here, so the reversed cell is the
**transpose**, not the adjoint. Alternating the two cells yields both
Carr–Purcell paths. Unitarity converts their real overlap into one minus
their squared Frobenius difference divided by twice the full Hilbert
dimension; this avoids subtracting two almost equal trace contributions
when computing weak modulation.
