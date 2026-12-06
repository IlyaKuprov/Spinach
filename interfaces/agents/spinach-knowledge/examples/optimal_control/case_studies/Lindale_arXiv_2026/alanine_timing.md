# examples/optimal_control/case_studies/Lindale_arXiv_2026/alanine_timing.m

[Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1), §2.5, Fig. 3, and Table 1.

`data=alanine_timing()` measures production Spinach calls on 64 process workers at the starting waveform, not an optimisation trajectory or a comparison with SIMPSON. The three tiers are the 8-point and 64-point coil maps on resonance and the 64-point map with the 3 × 3 shift grid. Full objective counts are 1,800, 14,400, and 129,600; the selected batch in each tier uses one compiled HADES label, with 200, 800, and 800 cases, respectively. The monitor uses its compiled fixed selection. All calls preserve the original quadrature weights of the selected cases.

The sampled GRAPE gradient is exact for its subset and includes the instrument-map derivative. It uses at most one case from each occupied worker, balancing rotor phases and then shift pairs where the resident cases permit. `sample_counts` gives the phase-by-shift count matrix. Each measured call records elapsed seconds, signed transfer, and the assigned positive-weight workload per worker, including the number of active workers and maximum case count. Pool and model setup time is separate, and `batch_cold` is the first call and `batch_warm` immediately repeats the identical batch. Use the latter for steady-state throughput.

`full_grad_est_s` is **not measured**. It adds one measured full objective time to the matched-sample gradient-minus-value time multiplied by the ratio of maximum full to sample worker loads. This uses the full call to account for forward propagation and common per-call overhead. It assumes similar incremental derivative cost per case and can still overcount extra gradient-specific overhead; a nonpositive measured increment yields NaN. It predicts neither an iteration nor a time to convergence. Windows memory counters are MATLAB client snapshots, not worker, process-tree, or peak memory; elsewhere they are NaN. The measured run used a hard one-hour external deadline; the example can run elsewhere with an equivalent process pool. `full_grad` contains a measured full gradient for the first tier and, if elapsed time and the estimate leave 30 minutes for the final tier, also for the on-resonance 64-point tier. The highest-tier full gradient is extrapolated, not run.

The measured probe took about 11 min with 64 workers and no concurrent benchmark jobs. Per-call times are in seconds:

| Coil and offsets | Batch cold | Batch warm | Monitor | Full objective | Full gradient |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8-point, on resonance | 1.02 | 0.42 | 0.52 | 1.38 | 58.8 (measured) |
| 64-point, on resonance | 3.57 | 0.60 | 1.66 | 9.14 | 447 (measured) |
| 64-point, nine shift pairs | 3.77 | 0.64 | 1.65 | 59.2 | 4,270 (estimated, not measured) |

Powder and RF quadratures: see the [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md).
