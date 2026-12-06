# Eight-point alanine coil comparison

The top panel of Fig. 3 of [Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1) concerns an on-resonance, conventional coil map. This implementation has 1,800 full physical cases and 200 per HADES draw. It compares HADES with Spinach LBFGS-GRAPE, not SIMPSON.

The shipped `[3000 100]` run took 4 h 44 min on 64 workers, including setup and rescoring. Both optimisers stopped at their iteration caps, not by convergence.

| Optimiser | Fit time | Iterations | Evaluations | Final monitor | Final full grid |
| --- | ---: | ---: | --- | ---: | ---: |
| HADES | 68.8 min | 3,000 | 18,446 objective calls | 41.5% | 43.5% |
| LBFGS | 3.55 h | 100 | 108 gradient calls | 48.9% | 53.9% |

On the fixed monitor, HADES and LBFGS reached 30% at 1,750 s and 1,743 s, respectively; at 1 h the traces showed 40.8% and 44.8%. The paper reports 54.6% for HADES and 56.0% for CG-GRAPE after about 11 h on 16 cores. The Spinach run does not reproduce those endpoints and is not a matched timing comparison.

See the [shared model](alanine_mas.md) for differences from the deposited benchmark. Powder and RF quadratures: see the [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md).
