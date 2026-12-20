# examples/relaxation_theory/trosy_selenium.m

- Source: [examples/relaxation_theory/trosy_selenium.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/relaxation_theory/trosy_selenium.m)
- Signature: `trosy_selenium()`

## Purpose

Calculate transverse relaxation matrix elements versus field for selenium and its directly bonded carbon in ethylselenol. The source estimates a runtime of minutes.

## Model and relaxation pathway

The model uses `77Se` and `13C`. Gaussian assumes spin-zero `80Se` in this log, which `g2spinach` refuses, so the example sets the selenium entry of `props.isotopes` to `77Se` before the import. The code reads `../standard_systems/ethylselenol.out`, converts its carbon and selenium data with `g2spinach`, and takes Zeeman matrices and coordinates from converted-data entries 3 (selenium) and 2 (carbon). For Gaussian shielding tensor `S`, the chemical-shift tensors in ppm are `−S` for selenium and `186.38 I − S` for carbon, where `I` is the identity matrix. Both selected nuclei are spin-half isotopes, and this model contains no quadrupolar nucleus or quadrupolar interaction.

Relaxation is explicitly Redfield, with lab-frame relaxation, zero equilibrium, and a 25 ns correlation time; the basis uses `sphten-liouv` with no approximation. The coordinates and chemical-shift tensors feed the dipolar and anisotropic-shielding relaxation terms. The script evaluates normalised selenium and carbon transverse coherences plus opposite-sign two-spin operator combinations (selenium raising coherence paired with selenium-plus-carbon-longitudinal coherence, and the analogous carbon pair). These branches give the TROSY-style relaxation-interference comparison. The source does not separately output a CSA–dipolar cross-correlation term and does not call a stochastic-Liouville solver.

## Calculation and output

Twenty proton Larmor frequencies from 200 to 800 MHz are converted to fields with `2*pi*lin_freq*1e6/spin('1H')`. At every field the spin system, basis, and Redfield relaxation superoperator are rebuilt, and six decay rates are evaluated. Separate plots show selenium and carbon rates against proton Larmor frequency in MHz. The vertical axis reads “Relaxation matrix element, Hz”, but each curve shows the projected decay rate `-v'*R*v` in s⁻¹ for a normalised coherence `v`. This is a model calculation, not a pulse sequence or measured spectrum.
