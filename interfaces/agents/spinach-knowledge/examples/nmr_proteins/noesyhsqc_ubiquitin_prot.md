# examples/nmr_proteins/noesyhsqc_ubiquitin_prot.m

- MATLAB implementation: [examples/nmr_proteins/noesyhsqc_ubiquitin_prot.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_proteins/noesyhsqc_ubiquitin_prot.m)

Source: https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_proteins/noesyhsqc_ubiquitin_prot.m

This driver simulates a three-dimensional ¹H–¹⁵N–¹H NOESY-HSQC spectrum for ¹⁵N-labelled ubiquitin, assuming the protein is not ¹³C-labelled. Its comments specify a 900 MHz instrument and a 65 ms mixing time, and identify 1D3Z PDB and BMRB files as the molecular and shift inputs. Those files are simulation inputs, not an experimental spectrum supplied for comparison. The driver says the calculation takes hours.

The protein import requests all atom types, but `noshift='delete'` excludes sites without shift assignments from the spin list and coupling network. The model uses scalar couplings estimated by `guess_j_pro` and Redfield relaxation with a 5 ns correlation time. The magnetic-field parameter is 21.1356; the source does not state its unit. It also sets interaction and proximity cutoffs to 2.0 and 4.0. The driver removes ¹³C spins before building the basis. The nominal 90 Hz HSQC coupling sets the transfer delay `1/(4|J|)` to 2.78 ms without changing the model couplings. The sequence uses a 65 ms mixing time, dimensions with 128, 64, and 128 acquired points and zero-fill to 512, 256, and 512 points, offsets [4250 -10600 4250], and sweeps [10750 3000 10750]. The axes are labelled in ppm; the source gives no separate units for the offset or sweep values. The code does not specify the sequence's RF pulse shapes or durations in this driver: it delegates the experiment to the NOESY-HSQC sequence routine.

The simulation returns four sign-labelled signal components. After squared-cosine apodisation, the driver Fourier transforms the direct ¹H dimension (F3), then the indirect ¹⁵N dimension (F2), combining components for absorption-mode detection after each transform. It transforms the indirect ¹H dimension (F1) last. The plotted result is the negative real part of the resulting spectrum, rendered as positive contours by the 3D plotting call. The source labels the components by signs but does not name their coherence orders; no more specific coherence assignment is made here.

Protein structure, shift, and CSA inputs (where used) are loaded from
`examples/standard_systems/proteins`, resolved relative to the example file.
