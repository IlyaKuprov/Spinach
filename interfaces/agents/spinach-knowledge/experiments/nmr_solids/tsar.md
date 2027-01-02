# experiments/nmr_solids/tsar.m

Use `singlerot(spin_system,@tsar,parameters,'nmr')` to obtain coherent terminal transfer for a third-spin-assisted recoupling experiment in `zeeman-hilb`. The RF axes are in units of the positive MAS rate. Both RF operators change sign together in a negative `rf_ticks` block, as in PSPAR. Only the last block may end partway through a rotor period.

Set `parameters.ticks` to the positive integer number of propagation ticks per rotor period. The sequence obtains the rotor harmonics from the crystallite Hamiltonian stack and evaluates them at the negative-going midpoint phases `-2*pi*(s-1/2)/parameters.ticks`, starting at `s=1`. Full periods reuse the ordered one-period propagator for that RF setting; the last incomplete period uses its prefix.

The result has one row per proton RF amplitude and one column per heavy-spin RF amplitude. Each entry is the complex overlap of the detector with the final density matrix. Use `state` for the initial density matrix and `coil_state` for the unweighted detector. Powder averaging belongs to `singlerot`; taking the real part for a signed transfer map belongs to the example.
