# examples/optimal_control/bloch_siegert/bloch_siegert_b.m

- Signature: `bloch_siegert_b()`
- Source: [examples/optimal_control/bloch_siegert/bloch_siegert_b.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/optimal_control/bloch_siegert/bloch_siegert_b.m)

## Objective and spin model

The example designs a universal rotation pulse for one zero-shift `13C` spin at 28.18 T in the full `sphten-liouv` basis. The ensemble samples 101 equally spaced resonance offsets from −30 to +30 kHz using `Lz` as the offset operator. The source estimates many hours for the full plot.

The target action is defined on three normalised states: `Sx -> -Sz`, `Sy -> Sy`, and `Sz -> Sx`. The control operators are `Lx` and `Ly` on `13C`, with the NMR-assumption Hamiltonian as drift. The three initial and target states are passed together to the ensemble optimiser.

## Waveform parameterisation and comparison

Each of 20 random starts uses one guess, `randn(2,50)/10`, for both designs across 50 equally spaced nominal RF angular frequencies p from 0.001 to 0.3 times the absolute `13C` Larmor angular frequency (rad/s). Each pulse has 50 equal slices of duration `pi/(100*p)` seconds.

The 2,000 optimisations use regularised BFGS (`rbfgs`) via `fmaxnewton`, with at most 500 iterations and `tol_x=tol_g=1e-4`.

For every power, the code constructs optimiser settings with BSS off and on and optimises a `grape_xy` waveform under each. Both are then evaluated with the BSS-enabled settings using `ensemble`. The figure plots `1-fidelity` against relative power on a logarithmic scale.
