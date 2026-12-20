# Erratum: F10–H8 in fdnb.log

The archived total J table gives **9.30000 Hz** for atoms 10 and 8.
The four contributions (FC, SD, PSO, and DSO) give
13.7433 − 0.878094 − 3.19629 + 0.170629 = **9.839545 Hz**.
For these spin-half nuclei, the reduced coupling times the two nuclear
g-factors gives 0.335043 × (2 × 2.628867) × (2 × 2.792846) =
**9.83957 Hz**, consistent with the contributions at their printed precision.

The log is unchanged. For simulation, follow `dd_csa_xcorr_2`: remove
`props.j_couplings` after `gparse` and before `g2spinach`. This rebuilds
all scalar couplings from K using Spinach's isotope data, which need not
match the last digits obtained with the magnetic moments in the log.
