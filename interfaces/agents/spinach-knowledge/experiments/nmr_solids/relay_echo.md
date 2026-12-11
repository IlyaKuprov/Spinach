# experiments/nmr_solids/relay_echo.m

Liouville-space `singlerot` callback for finite-pulse homonuclear recoupling
on the isotope in `parameters.spins{1}`. The MAS rate must be finite and
non-zero; either sense of rotation is supported. A block must span an integer
number of rotor periods; it can contain many periods. Repeated blocks act on both
sides of total coherence-order ±2 selection. The sequence returns the
complex echo for each count, including the initial receiver overlap at zero.
