# Time-resolved HADES and LBFGS comparison

Runs the two optimisers from the same physical input. HADES uses Hz coordinates, while LBFGS uses 100 kHz per coordinate for numerical scaling. Both curves show signed transfer on the HADES monitor rather than comparing stochastic training scores with full-ensemble LBFGS scores. The LBFGS optimiser report selects accepted trial waveforms, which are rescored after timing. Final scores are reported independently on the complete physical ensemble.

Use `alanine_compare(coil,offsets,[hades_iterations lbfgs_iterations],workers)` to change the two iteration budgets without editing the case study. The `hades_input_hz` result feeds the shift map directly, before the RF bound and coil response.
