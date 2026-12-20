# experiments/overtone/overtone_a.m

MATLAB source: [experiments/overtone/overtone_a.m](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/overtone/overtone_a.m)

This function acquires an overtone signal in the frequency domain. Its input `spins` is a single-element cell array naming the overtone-active nucleus. The function does not implement overtone cross-polarisation or a pseudocontact-tensor calculation; it prepares an overtone frequency and delegates acquisition to `slowpass`.

## Inputs and frequency mapping

`spectrum=overtone_a(spin_system,parameters,H,R,K)` requires `spins`, `sweep`, `npoints`, `rho0`, and `coil`, together with the context-supplied matrices `H`, `R`, and `K`. `sweep` is a two-element frequency interval in Hz around the overtone frequency, and `npoints` is the requested positive integer sample count.

Each offset is subtracted from the overtone frequency `-2*spin(parameters.spins{1})*spin_system.inter.magnet/(2*pi)` in Hz. The subtraction uses double precision so integer saturation or single-precision rounding at the carrier does not erase the sweep. The mapped endpoints go to `slowpass` in their original order, without additional pulse or tensor construction.

## Output and limits

`spectrum` contains `npoints` frequency samples. In the default `parameters.mode='linear'`, acquisition detects the supplied state with `parameters.coil` and requires relaxation with non-thermalised `R` for the matrix inversion. In `'saturated'` mode, `slowpass` requires thermalised `R` and `parameters.irr_powers` (nutation frequency in Hz) and returns a steady-state spectrum independent of `rho0`. The wrapper still requires `rho0` in both modes. It does not specify a field-orientation or MAS sweep here.

https://spindynamics.org/wiki/index.php?title=overtone_a.m
