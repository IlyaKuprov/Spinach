# Alternating-phase MQ-to-CT conversion

`famn_conversion` compares terminal signed transfer (`Signed`) with the squared magnitude per squared train length in dwell ticks (`Rate`). It uses finite pulses propagated through a time-dependent rotor Hamiltonian, bounded discrete durations, and an independent held-out coupling and orientation set. Reported signed transfer is the real part of the coherently averaged overlap; the magnitude objective uses the full complex overlap.

The rotor clock continues through pulse boundaries: each candidate reuses the same time-ordered, phase-specific interval propagators on a grid sized by the longest allowed train.
