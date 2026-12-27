# PCS assignment completeness

Run `run_tests('pattern','kernel/pcs_groups')` to check that `pcs_combi_fit` rejects overlapping diamagnetic or paramagnetic assignments and a spin group with no observations. The latter case deliberately matches the isotope count to the remaining spins: checking only the expanded arrays cannot detect the lost shift pair.
