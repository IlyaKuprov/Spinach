# tests/kernel/test_levelpop.m

`kernel/levelpop` compares proton polarisation at 300 K in zero and opposite
10 fT fields with the spin-half Boltzmann prediction, tanh of half the signed
dimensionless gap. The tolerance is relative to the polarisation, so returning
zero for two indistinguishable rounded populations fails at non-zero field.
