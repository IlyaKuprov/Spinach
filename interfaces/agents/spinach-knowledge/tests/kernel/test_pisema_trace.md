# tests/kernel/test_pisema_trace.m

The `kernel/pisema_trace` test uses offsets on both spins and a secular
proton–nitrogen coupling. Its reference tilts the initial nitrogen
magnetisation analytically and propagates the two signed segments
separately with matrix exponentials in the spin-half product basis.
The complex proton signal resolves pulse order and preparation as well
as sampling at time zero. The sequence must reject reversed channels
even in a proton-first system, and must reject a zero segment duration.
