# examples/nmr_solids/tsar_matching.m

Maps signed terminal transfer against independent heavy-spin and proton RF amplitudes, including zero-RF controls. The PAIN-CP panels share one carbon/nitrogen RF amplitude and isolate full, direct-only, and proton-mediated coupling networks. PAR and PSPAR use the same carbon-pair model in frequency units at different fields and MAS rates; PSPAR reverses both RF phases in the second block. The grid is illustrative, not a converged powder map.

All five panels call the Hilbert-space `tsar` sequence through `singlerot`, which supplies the sampled rotor Hamiltonians and the powder average. With `parameters.ticks=16`, the sequence interpolates each crystallite Hamiltonian at 16 negative-going midpoint phases per turn. The PAIN-CP and PAR endpoint is 999 slice intervals after preparation; PSPAR applies 150 rotor periods at each RF phase. Only the measured endpoint is computed.
