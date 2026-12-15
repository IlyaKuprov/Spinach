# Per-call timing of the alanine benchmark

[Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1), §2.5, Fig. 3, and Table 1.

`alanine_timing()` is one self-contained file with no arguments. It measures production Spinach calls at the starting waveform, not an optimisation trajectory or a comparison with SIMPSON. The spin system, the rotor-phase drifts, and the starting pulse are built once. The loop over the three ensembles (8-point and 64-point coil maps on resonance, 64-point map with the 3 × 3 shift grid) rebuilds the coil-dependent distortions, weights, training groups, and monitor, then compiles and times. Full objective counts are 1,800, 14,400, and 129,600; the batch is the first compiled HADES group, with 200, 800, and 800 cases. All calls keep the original quadrature weights of the selected cases.

The batch is timed twice: the first call after compilation is cold and the immediate repeat is warm; use the latter for steady-state throughput. The full GRAPE gradient, including the instrument-map derivative, is timed on the two on-resonance ensembles. The gradient of the shift-grid ensemble covers nine times the cases of the 64-point one and is not run. Pool start and compilation are outside the timers. Nothing here predicts an iteration count or a time to convergence.

Measured on 64 process workers with no concurrent jobs, about 11 min in all. Seconds per call:

| Ensemble | Batch cold | Batch warm | Monitor | Full objective | Full gradient |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8-point, on resonance | 0.97 | 0.40 | 0.40 | 1.49 | 58.9 |
| 64-point, on resonance | 3.63 | 0.56 | 1.51 | 8.81 | 472.5 |
| 64-point, nine shift pairs | 3.67 | 0.62 | 1.53 | 57.47 | not run |

Differences from the deposited benchmark, and the powder and RF quadratures: see the [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md).
