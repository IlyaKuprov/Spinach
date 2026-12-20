# examples/optimal_control/features_keyhole.m

- Signature: `features_keyhole()`
- Source: [examples/optimal_control/features_keyhole.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/optimal_control/features_keyhole.m)

## Purpose and model

The script designs a simulated transfer from 1H longitudinal magnetisation to 19F in a 9.4 T 1H-13C-19F model. Chemical shifts are zero and the scalar couplings are 140 Hz (1H-13C) and -160 Hz (13C-19F). The model is specified in code; no experimental data are imported.

## Keyhole and controls

Six x/y controls address the three nuclei. The pulse has 100 piecewise-constant intervals of 100 microseconds each (10 ms total), and five RF levels span `2*pi*800` to `2*pi*1200` rad/s. After interval 40 (4 ms), the keyhole `correlation(spin_system,rho,2,'all')` retains only two-spin correlations across the system. The final target remains 19F longitudinal magnetisation.

The optimisation uses the NS and SNS penalties with weights 0.1 and 100, respectively, `lbfgs`, and a 200-iteration limit. It calls `fmaxnewton` with `@grape_xy` and a random guess `randn(6,100)/3`, and enables correlation-order, per-spin, x/y-control, and spectrogram plots.

## Output and limits

The optimised waveform is scaled by the mean power, propagated with `shaped_pulse_xy` using `expv-pwc`, and assessed by the real final target-state overlap. This check is one propagation, not a reported power-ensemble table. The result is a numerical model simulation; the example does not establish experimental or hardware performance.
