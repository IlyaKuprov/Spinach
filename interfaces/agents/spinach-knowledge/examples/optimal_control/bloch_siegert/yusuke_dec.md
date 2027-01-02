# Proton detection during nitrogen decoupling

`yusuke_dec()` simulates a spinning amide ¹H–¹⁴N pair under continuous-wave
¹⁴N irradiation. It averages spectra over the RF amplitude distribution and
includes the field-dependent Ramsey shift of ¹H.

The initial proton coherence is a density contribution, but the receiver is
the unweighted proton raising operator from `coil_state`. For unit concentration
the rotor-synchronous signal starts at 1/2, independently of the nitrogen
spectator. The plotted relative heights divide out a common amplitude factor
and therefore cannot validate the absolute detection scale.
