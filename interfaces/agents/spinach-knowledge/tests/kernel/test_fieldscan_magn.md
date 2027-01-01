# tests/kernel/test_fieldscan_magn.m

A longitudinal sweep conserves the initial thermal moment of an isotropic spin-half electron. For g = 2 the moment in Bohr magnetons is tanh(μB B₀ / kT), where B₀ is the starting field. The test checks both samples against this value and requires rejection of a system constructed at 2 T, which would otherwise double the Zeeman splitting without changing the reported grid.
