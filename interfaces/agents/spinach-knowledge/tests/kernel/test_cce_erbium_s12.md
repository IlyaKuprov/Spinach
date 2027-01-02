# tests/kernel/test_cce_erbium_s12.m — analytical Hahn pair selection

The partial-exclusion control drops the interaction of physical spins 2 and 3, including explicit exchange, and compares the two surviving pair factors with dense propagation. It exercises both single-pair blocks and a block containing an excluded and a retained pair. Spin removal checks that incident exclusions disappear and surviving exclusions still suppress the correct dipoles.

The registered `kernel/cce_erbium_s12` test checks the analytical [secular CCE-2 pair product](../../kernel/cce/cce_secular_pairs.md) used in the Er:CaWO₄ Fig. S12 example. Dense four-dimensional Hahn propagation independently reconstructs the echo for a three-site tungsten bath with resolvable decay. Singleton and zero-detuning controls require exact unity. It exercises the same numerical function as the figure without sampling the paper-scale ensembles or opening figures.
