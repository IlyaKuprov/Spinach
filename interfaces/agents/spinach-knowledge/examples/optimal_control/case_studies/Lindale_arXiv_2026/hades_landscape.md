# hades_landscape

`hades_landscape()` compares the effect of probe displacement on HADES
with unmodified LBFGS, using a spin excitation problem in the spirit of
Fig. 2 of [Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1).
It does not reproduce the paper's model objective.

Two resonant, rectangular 250 µs pulses act on proton longitudinal
magnetisation; only the x amplitude in the first pulse and the y
amplitude in the second pulse are free. The target is positive x
magnetisation. Two RF scales, 1 and 5 relative to 1 kHz, have weights
0.8 and 0.2. For nominal flip angles (a,b) in radians, the real,
normalised overlap is

```text
0.8 cos(a) sin(b) + 0.2 cos(5a) sin(5b).
```

The fifth harmonic creates subsidiary maxima. The contour uses this
formula for display; all optimiser calls and reported endpoint overlaps
use Spinach's weighted `grape_xy` simulation. Both HADES runs evaluate the
same full ensemble and restart the same random stream. In this
two-coordinate problem each HADES probe selects one free amplitude. A
nominal displacement of π/5 radians cancels the fifth harmonic in
the central **first** difference along either axis, unlike the 0.02 rad
probe. The second difference and step acceptance still use the physical
overlap, not a smoothed objective. Neither probe changes the underlying
spin problem.

With the supplied seed and initial angles (4.58°, 31.51°), the starting
overlap was 0.487119027861, and the norm of the gradient in the two
free normalised amplitudes was 0.392861674260. LBFGS and small-probe
HADES remained near the subsidiary peak at (0°, 27°); large-probe
HADES reached the higher peak's neighbourhood near (0°, 90°).

| Method | Returned overlap | Iterations | Objective calls (with gradient) |
| --- | ---: | ---: | ---: |
| LBFGS | 0.504617917093 | 3 | 6 (6) |
| HADES, small probe | 0.495752600434 | 40 | 127 (0) |
| HADES, large probe | 0.999968249448 | 40 | 130 (0) |

Calls are the optimiser's counters, excluding the separate start and
endpoint checks. The contour agreed with the simulated values at the
four marked points to within 9.5 × 10⁻¹². These endpoints illustrate a
probe-scale effect for this start and seed, not a convergence or
cost-matched performance guarantee.

A one-worker run took 36 s; a separate MATLAB R2026b run took about 45 s including pool startup.
