# examples/optimal_control/state_transfer_pro.m

Source: [examples/optimal_control/state_transfer_pro.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/optimal_control/state_transfer_pro.m)

- Signature: `state_transfer_pro()`

## Design objective

The transfer is from longitudinal Hα (spin 2) to carbonyl carbon (spin 5). In order, the spins are N(i), HA, CA, CB, C′ and N(i+1); the shifts are [119.79, 4.26, 57.32, 27.71, 177.25, 115.55] ppm at 9.4 T. The [BMRB filtered glutamine Hα mean](https://bmrb.io/ref_info/csstats.php?restype=aa&set=filt) supplies a representative shift, not a residue assignment.

The one-bond couplings in Hz are N–CA −11, HA–CA 140, CA–CB 35, CA–C′ 55 and C′–N(i+1) −15. The seven two-bond terms are rounded signed medians from [Schmidt et al.](https://doi.org/10.1002/prot.22672), BMRB entries 16581–16584. In Hz these are N–HA +0.71, N–CB −0.35, N–C′ −0.06, HA–CB −4.6, HA–C′ −4.5, CA–N(i+1) −8.2 and CB–C′ −0.41. This is a representative two-bond model; no backbone torsion is specified for longer-range couplings. The normalised states are longitudinal operators in a spherical-tensor Liouville basis with correlations through order four.

## Robust pulse design

Three channels control `1H`, `13C`, and `15N`, with x/y controls for each. The ensemble contains three offsets per channel on the grid −100, 0, and 100 Hz. The proton carrier is set from the HA shift. Carbon and nitrogen carriers are 10000 and −4800 Hz. Five RF power levels span `2*pi*0.9e3` to `2*pi*1.1e3 rad/s`. The waveform has 500 slices of 40 microseconds each (20 ms total), uses the `NS` penalty with weight 0.01, and allows up to 500 LBFGS iterations.

The random 6-by-500 initial guess is seeded with a short y-control segment on the proton channel and a terminal y-control segment on the carbon channel; these are starting-guess features, not a claim about the optimised waveform. `fmaxnewton` is called with `@grape_xy`; the resulting pulse is scaled by the mean power level and propagated with `shaped_pulse_xy`.

## What the example reports

The script computes and reports `real(rho_targ'*rho)` after the test propagation. The source gives no numerical value for the computed overlap or optimisation fidelity. The source estimates calculation time as hours. It cites [DOI 10.1016/j.jmr.2011.07.023](https://doi.org/10.1016/j.jmr.2011.07.023).
