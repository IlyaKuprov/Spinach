# examples/nmr_solids/fitting/vanadium_csa_nqi/vfit_4sim_ik.m

- Signature: vfit_4sim_ik()

## Purpose and data

The example jointly fits four ⁵¹V MAS NMR spectra to chemical-shift and quadrupolar tensor parameters. It loads v12_29_dec15.spc, v12_31_dec15.spc, v12_33_dec15.spc, and v12_35_dec15.spc, applies a Savitzky–Golay filter of order 3 and window length 51, crops the signal columns to indices 6200–10000, and normalises each retained segment to its own maximum before padding to 4096 points. The source describes calculation time as hours and says it is much faster with a GPU; however, the GPU-enable line in the fitting function is commented out. Neither a timing nor GPU execution was measured here.

## Shared spin model and optimiser inputs

Each trial uses one ⁵¹V spin at 14.1 T with an `sphten-liouv` basis, no approximation, and projection +1. The chemical-shift parameters are `cs_iso=params(1)` and `cs_aniso=-params(2)` in ppm, with asymmetry `cs_eta=params(3)`. The principal values in ppm are:

- `cs_iso-0.5*cs_aniso*(cs_eta+1)`
- `cs_iso+0.5*cs_aniso*(cs_eta-1)`
- `cs_iso+cs_aniso`

The optimiser starts from [-669.0, 564.0, 0.255, 82.0, 180.0, 19.0, 3.72, 0.62], giving initial principal values [−315.09, −458.91, −1233.00] ppm. The chemical-shift Euler angles in entries 4–6 are converted from degrees to radians. For spin 7/2, `eeqq2nqi` takes the quadrupolar coupling `params(7)*1e6` in Hz and asymmetry `params(8)`.

Each measured ppm axis is converted to Hz at the model field. Its sample 2049 sets the carrier, and its mean step multiplied by 4096 sets the sweep. This aligns the shifted FFT bins with the measured samples without recentering the tensor.

## Four MAS calculations and observable

The same model is simulated at MAS rates of 41000, 38500, 36000, and 34000 Hz for spectra 35, 33, 31, and 29, respectively. All four use the rep_2ang_200pts_oct powder grid, maximum rank 30, 4096 points and zero-fill 4096, with the plotted chemical-shift axis in ppm. Each FID is Gaussian-apodised with the code value 13000.0, Fourier-transformed and normalised to its maximum absolute value. The source plots input and simulated real spectra in four panels and minimises the sum of the four squared real-spectrum residual norms using fminsearch.

This is a four-spectrum fitting wrapper around singlerot and acquire, not a CP or HMQC sequence; it specifies no RF/contact-transfer condition. It describes input spectra and a model objective, but contains no saved best-fit result. No DOI is given in the source.

Source: https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_solids/fitting/vanadium_csa_nqi/vfit_4sim_ik.m

Zero track elimination is explicitly enabled with `zte` in `sys.enable`.
