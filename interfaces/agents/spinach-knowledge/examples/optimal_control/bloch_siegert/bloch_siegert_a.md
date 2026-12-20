# examples/optimal_control/bloch_siegert/bloch_siegert_a.m

- Signature: `bloch_siegert_a()`
- Source: [examples/optimal_control/bloch_siegert/bloch_siegert_a.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/optimal_control/bloch_siegert/bloch_siegert_a.m)

## Objective and spin model

The objective is a universal +90° rotation about y: `Sx -> -Sz`, `Sy -> Sy`, and `Sz -> Sx`. The model is one on-resonance `1H` spin at 14.1 T with zero chemical shift in the full `sphten-liouv` basis. The states are normalised separately. The drift is the NMR-assumption Hamiltonian and the controls are proton `Lx` and `Ly`. The source estimates many hours for the full plot.

## Waveform parameterisation and comparison

Each of 20 random starts uses one guess, `randn(2,25)/3`, for both designs across 50 equally spaced nominal RF angular frequencies p from 0.001 to 0.3 times the absolute `1H` Larmor angular frequency (rad/s). At each p, the optimisation covers 11 equally spaced RF levels from 0.8p to 1.2p with mean p. Each pulse has 25 equal slices of duration `pi/(20*p)` seconds.

The 2,000 optimisations use regularised BFGS (`rbfgs`) via `fmaxnewton`, with at most 500 iterations and `tol_x=tol_g=1e-4`. The norm-square penalty (`NS`) has weight 0.001.

At each power it constructs settings with Bloch-Siegert (BSS) correction disabled and enabled, then optimises one `grape_xy` waveform for each setting. Both waveforms are evaluated with the BSS-enabled settings via `ensemble`. The plotted quantity is terminal infidelity, `1-fidelity`, against relative control power, with a logarithmic vertical axis. Both designs are therefore evaluated in the presence of BSS physics.
