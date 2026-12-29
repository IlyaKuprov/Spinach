# examples/nmr_solids/fitting/vanadium_csa_nqi/vfit_4sim_ik.m

- Signature: vfit_4sim_ik()

## Purpose and data

The example jointly fits four ⁵¹V MAS NMR spectra to chemical-shift and quadrupolar tensor parameters. It loads v12_29_dec15.spc, v12_31_dec15.spc, v12_33_dec15.spc, and v12_35_dec15.spc, applies a Savitzky–Golay filter of order 3 and window length 51, crops the signal columns to indices 6200–10000, and normalises each retained segment to its own maximum without treating padding as measured data. All 4096 samples of the calibration axis are retained for the FFT. The example uses the Signal Processing and Optimization Toolboxes.

## Shared spin model and optimiser inputs

Each trial uses one ⁵¹V spin at 14.1 T with an `sphten-liouv` basis, no approximation, and projection +1. The chemical-shift parameters are `cs_iso=params(1)` and `cs_aniso=-params(2)` in ppm, with asymmetry `cs_eta=params(3)`. The principal values in ppm are:

- `cs_iso-0.5*cs_aniso*(cs_eta+1)`
- `cs_iso+0.5*cs_aniso*(cs_eta-1)`
- `cs_iso+cs_aniso`

The starting vector is [−668, 1010, 0.85, 78, 103, 174, 1.21, 0.35]. It places the centre band near the measured maxima and starts the fitted Euler angles away from the singular beta = 180° orientation. The sideband intensities guided the initial anisotropy and quadrupolar coupling; they are not independent tensor measurements. Euler angles are in degrees, the coupling is in MHz and both asymmetries are restricted to [0,1]. The anisotropy magnitude and coupling are nonnegative.

Each measured ppm axis is converted to Hz at the model field. Its sample 2049 sets the carrier, and its mean step multiplied by 4096 sets the sweep. This aligns the shifted FFT bins with the measured samples without recentering the tensor.

## Four MAS calculations and observable

The same model is simulated at MAS rates of 41000, 38500, 36000, and 34000 Hz for spectra 35, 33, 31, and 29, respectively. All four use the rep_2ang_200pts_oct powder grid, maximum rank 30, 4096 points and zero-fill 4096, with the plotted chemical-shift axis in ppm. Each FID is Gaussian-apodised with the code value 13000.0, Fourier-transformed and normalised to its maximum absolute value. Bounded `lsqnonlin` with Jacobian scaling and central differences minimises the joint real-spectrum residual over 3801 measured samples per trace. The displayed parameters and overlay are from the accepted solution, not a finite-difference trial. Four labelled panels show experiment and fit with chemical shift decreasing to the right. A nonpositive exit flag is reported as a failed fit. A local minimum need not identify a unique tensor.

This is a four-spectrum fitting wrapper around singlerot and acquire, not a CP or HMQC sequence; it specifies no RF/contact-transfer condition. It describes input spectra and a model objective, but contains no saved best-fit result. No DOI is given in the source.

Source: https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_solids/fitting/vanadium_csa_nqi/vfit_4sim_ik.m

Trajectory-level reduction is disabled so that the propagation space stays fixed across nearby parameter evaluations.
