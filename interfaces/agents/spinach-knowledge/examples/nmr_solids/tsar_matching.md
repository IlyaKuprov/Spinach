# examples/nmr_solids/tsar_matching.m

Maps signed terminal transfer against independent heavy-spin and proton RF amplitudes, including zero-RF controls. The PAIN-CP panels share one carbon/nitrogen RF amplitude and isolate full, direct-only, and proton-mediated coupling networks. PAR and PSPAR use the same carbon-pair model in frequency units at different fields and MAS rates; PSPAR reverses both RF phases in the second block. The grid is illustrative, not a converged powder map.

The Hilbert-space sequence uses `singlerot` for the sampled rotor Hamiltonians and powder average. The PAIN-CP and PAR endpoint is 999 slice intervals after preparation; PSPAR applies 150 rotor periods at each RF phase. Only the measured endpoint is computed.
