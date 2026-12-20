# experiments/nmr_solids/tedor.m

Use with Liouville-space `singlerot` for a pair of distinct spin-1/2 isotopes. Supply the two isotope labels as a cell row of character rows and the sequence name as a character row. The RF amplitude must be at least the absolute spinning rate so that a finite pi pulse fits into half a rotor period.

For the standard pathways, set `parameters.rho0` on the first isotope before calling `singlerot`. Set `parameters.coil` on the second isotope for direct detection or on the first for either ZF variant. Changing `parameters.sequence` alone leaves the receiver unchanged; custom observables are also possible.

The direct sequence builds antiphase coherence on the first channel, converts with simultaneous finite quarter turns, and detects the second channel immediately and then once per rotor period using the prepared-channel inversion train. Direct acquisition requires `parameters.npoints`; the ZF variants return one echo per mixing count and do not use this field.

Both Z-filtered (ZF) sequences detect the prepared channel after two recoupling sandwiches. `zf-cycle` subtracts the opposite-phase branch from the equal-phase branch with the receiver signs included. `zf-filter` instead retains the first-channel single-quantum coherences that are diagonal on the partner. They are not interchangeable. Complex outputs are kept through powder averaging.
