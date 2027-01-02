# examples/nmr_solids/fslghetcor_mas_gly.m

- Signature: fslghetcor_mas_gly()

## Purpose and spin model

This script sets up an FSLG-HETCOR calculation for alpha-glycine powder under MAS. It imports a PCM-DFT spin system from the relative-path glycine.log file with two ¹³C and five ¹H labels, then assigns isotropic chemical-shift values: 176.4 and 43.6 for the two carbons, 2.6 and 3.8 for the alpha protons, and 8.0 for each of the three nitrogen-bound protons. The source labels these as alpha-glycine shifts but does not annotate their units. The remaining spin-system interactions come from the parsed input log; this script does not print their tensor values. It sets sys.magnet to 9.4 and comments that this is a 400 MHz spectrometer. The coupling tensor 2-norm cutoff is 200 Hz (`sys.tols.inter_cutoff=200`). The basis is sphten-liouv with IK-0 approximation and inter-level 4.

Initial state is ¹H Lz and detection is on ¹³C L+. The experiment invokes fslghetcor through singlerot, so the method is heteronuclear correlation with frequency-switched Lee–Goldburg (FSLG) rather than an HMQC sequence.

## MAS, transfer, and acquisition settings

The code sets the MAS-rate value to 10000 (without a unit comment), uses the rep_2ang_100pts_sph powder grid and maximum rank 7, and passes high-power RF amplitude 83e3 Hz, CP powers [60e3, 50e3] Hz, and a contact duration of 1e-4 seconds. It uses four FSLG blocks. The two CP amplitudes are code-set parameters; the script does not report a separately measured or calibrated Hartmann–Hahn match.

The parameter vectors use [F1 F2] order: `npoints=[128 512]` and `zerofill=[512 2048]`. Each FID has 512 direct-time rows and 128 indirect-time columns. The F2 sweep is 1/(33e-6); the F1 sweep is calculated from the high-power amplitude and block count with the explicit magic-angle scaling in the source. The simulation uses transmitter offsets of 2000 Hz for ¹H and 10000 Hz for ¹³C. Only after processing does the example set the F1 offset to zero for plotting, leaving F2 at 10000 Hz.

## Processing and plotted observable

The simulation returns cosine and sine channels, each apodised with squared-cosine windows in both dimensions. Both channels are Fourier transformed along dimension 1 (direct F2, 2048 points). The States combination `real(f1_cos)+1i*real(f1_sin)` is then Fourier transformed along dimension 2 (indirect F1, 512 points). It plots the real 2D spectrum. The source comment estimates hours on an NVIDIA Tesla A100 and longer on CPU, but GPU arithmetic is commented out in this function. The wrapper call defines the FSLG-HETCOR simulation settings but does not document unlisted sequence internals. The source reports no measured spectrum or transfer-efficiency result. No DOI is given in the source.

Source: https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_solids/fslghetcor_mas_gly.m

Zero track elimination is explicitly enabled with `zte` in `sys.enable`.
