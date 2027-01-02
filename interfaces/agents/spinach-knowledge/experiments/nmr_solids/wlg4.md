# experiments/nmr_solids/wlg4.m

Call `singlerot(spin_system,@wlg4,parameters,'nmr')` for coherent windowed
LG4 in Zeeman Hilbert space. Supply one isotope in `parameters.spins` and
the transverse RF amplitude in `parameters.rf` (Hz). The phases are 55°,
235°, 125°, and 305°, with offsets alternating between `+rf/sqrt(2)` and
`-rf/sqrt(2)`. This is the phase and offset train in Grenoble's SIMPSON
wlg4.in, related to [Halse et al.](https://doi.org/10.1002/ijch.201300101).

Each pulse makes one full turn about the effective field in
`1/(sqrt(3/2)*rf)` seconds. Odd samples follow the first pulse pair and
even samples the second, each followed by an RF-free `parameters.window`
(seconds). The first sample is at one dwell, not at time zero: the
sampling interval includes both pulses and the free window.

Each event is divided into equal steps no longer than `parameters.max_step`
(seconds), so no step crosses an RF switch. The context's rotor-phase
Hamiltonians are Fourier-interpolated at the step midpoints using its
signed rotor frequency and retained harmonics. Relaxation and kinetics
must be zero. With initial density matrix `rho0` and detection operator
`coil` in `parameters`, the result is a complex row of `npoints` receiver
overlaps without rephasing. Use `state` for `rho0` and `coil_state` for
`coil`; the receiver applies no further normalisation.
