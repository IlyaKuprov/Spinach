# Adaptive alanine coil comparison

The middle panel of Fig. 3 of [Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1) uses the denser RF map at the central shifts. The 192 volume elements, 25 crystallites, and three matched rotor phases give 14,400 full cases; each HADES draw uses 800.

Only the first 80 min of HADES were run on 64 workers. This reached 1,230 of 3,000 iterations at about 3.9 s per iteration, with best monitor transfer 18.1%. This is not an endpoint or a completed comparison with LBFGS.

See the [shared model](alanine_mas.md) for differences from the deposited benchmark. Powder and RF quadratures: see the [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md).
