# Eight-point alanine coil comparison

The top panel of Fig. 3 of [Lindale, Sarkar, and Reif, arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1) concerns an on-resonance, conventional coil map. This implementation has 1,800 full physical cases and 200 per HADES draw. It compares HADES with Spinach LBFGS-GRAPE, not SIMPSON.

The example is one self-contained file with no arguments: four-spin high-field Hilbert-space system, rotor-phase drifts, RF bound, probe response, coil gains, ensemble weights, training groups, monitor, both fits, and the plot. The tabulated shift and dipolar tensors and crystallite orientations use passive Euler angles; `euler_inv` converts them, `anas2mat` builds the shift tensors (its anisotropy is 3/2 of the tabulated reduced one), and the dipolar tensors enter through `inter.coupling.eigs` and `inter.coupling.euler`. Drift Hamiltonians come from `rotor_orient` at the rotor phase of each waveform node; the reference tilts its rotor by minus the magic angle, which appears as a shift of π in that phase. Physical weights require the same initial rotor phase in the drift and the transmit map. The two RF channel magnitudes are bounded before the exponential probe response and the complex spatial gains; coil weights do not scale the transmit amplitude. The input waveform is in Hz before hardware mapping. The source is the unnormalised sum of three proton z operators; the carbon x detector is divided by its squared Hilbert norm, which preserves the signed magnetisation transfer. The fixed monitor uses the nearest-to-zero entry on each transmitter-shift axis, not necessarily the middle index.

HADES runs in Hz coordinates and LBFGS in units of 100 kHz for numerical scaling, from the same starting pulse. Both report their progress on the console, where the HADES check lines give the signed transfer on the fixed monitor; the example plots no convergence curves. The transfers of both final pulses on the complete physical ensemble are printed at the end.

A run with limits of 3,000 HADES and 100 LBFGS iterations took 4 h 44 min on 64 workers. Both optimisers stopped at their iteration caps, not by convergence. It was made before the example was folded into one file, with the same model and optimiser settings.

| Optimiser | Fit time | Iterations | Evaluations | Final full grid |
| --- | ---: | ---: | --- | ---: |
| HADES | 68.8 min | 3,000 | 18,446 objective calls | 43.5% |
| LBFGS | 3.55 h | 100 | 108 gradient calls | 53.9% |

The paper reports 54.6% for HADES and 56.0% for CG-GRAPE after about 11 h on 16 cores. The Spinach run does not reproduce those endpoints and is not a matched timing comparison.

Differences from the deposited benchmark, and the powder and RF quadratures: see the [data manifest](../../../../../../../examples/optimal_control/case_studies/Lindale_arXiv_2026/data/README.md).
