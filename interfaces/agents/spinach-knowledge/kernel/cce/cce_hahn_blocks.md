# kernel/cce/cce_hahn_blocks.m

The analytical Hahn context and the direct [pair product](cce_pair_product.md) share one secular spin-½ calculation. For bath indices a < b the lower-triangular exchange entry (b,a) is J in rad/s. The separate logical mask at (b,a) removes that pair before dipolar evaluation or screening. An empty mask selects every pair.

Allowed pairs contribute through the flip-flop coefficient Dzz − 2J and longitudinal detuning Aₐ − Aᵦ. Zero splitting contributes unity. The screening budget is divided over the complete pair family, so dropping a physical pair does not increase any other pair’s allowance. The returned bound accounts for screened pairs, not physical exclusions or roundoff.
