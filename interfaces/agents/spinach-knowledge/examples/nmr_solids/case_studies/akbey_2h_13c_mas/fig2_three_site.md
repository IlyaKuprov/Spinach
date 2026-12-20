# examples/nmr_solids/case_studies/akbey_2h_13c_mas/fig2_three_site.m

- MATLAB implementation: [examples/nmr_solids/case_studies/akbey_2h_13c_mas/fig2_three_site.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_solids/case_studies/akbey_2h_13c_mas/fig2_three_site.m)

Source: https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_solids/case_studies/akbey_2h_13c_mas/fig2_three_site.m

This example simulates the three-site position exchange of a deuterium nucleus. The sites differ in quadrupolar tensor orientation; no site-specific chemical shift difference is supplied. The calculation targets Figure 2 of the cited paper. The spin-system entries are three ²H chemical sites, with equal concentrations and six directed exchange records at rate 1e4. The driver constructs a separate quadrupolar tensor for each site using weblab2nqi(0.16e6, 0, 1, 0, acos(1/3), 2*pi/3). The equivalent population generator is 1e4 times [-2, 1, 1; 1, -2, 1; 1, 1, -2], with concentrations [1, 1, 1]. The source does not annotate units for these inputs. It sets the magnetic-field parameter to 9.4; the source does not annotate a unit for this value, the quadrupolar-helper inputs, or the exchange rates.

Direct ²H acquisition at 8.5 kHz MAS uses a 400 kHz sweep and a 2.5 µs dwell, not an integer multiple of the 117.65 µs rotor period. The simulation prepares and detects ²H transverse coherence using L+ operators. The rotor axis is [sqrt(2/3) 0 sqrt(1/3)]. The powder grid is rep_2ang_800pts_sph and the maximum rank is 25. The spectral setup uses offset 0, 1024 acquired and zero-filled points, and an axis labelled in kHz; the axis is inverted. No explicit RF pulse is specified in this driver.

No apodisation is applied. The output plot is the real part of the Fourier-transformed simulated FID. The source cites Figure 2 of Umit Akbey et al., Journal of Magnetic Resonance (2021), DOI: https://doi.org/10.1016/j.jmr.2021.106974.

The exchange network is declared as directed first-order reaction records, one for each ordered pair of distinct sites, with rate `1e4` and a one-spin atom match. Initial coherence uses concentration-weighted `state`; detection uses unweighted `coil_state`.
