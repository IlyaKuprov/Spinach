# test_period_lines.m

The `kernel/period_lines` regression synthesises a complex FID from the discrete Floquet lines of a noncommuting rotor period and compares it with time acquisition. Bin-centred and off-bin tones exercise the same finite observation window; an identity period tests coherent summation of coincident lines under a change of basis.

Reference products for reversed rotation and a shifted RF schedule check chronological ordering. Requesting only the two period boundaries must give the same matrices as selecting those boundaries from the full prefix list.
