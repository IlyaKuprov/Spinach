# experiments/cpmg.m

- MATLAB implementation: [experiments/cpmg.m](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/cpmg.m)

- Signature: `fid=cpmg(spin_system,parameters,H,R,K)`

## Purpose and signal

This routine generates a Carr–Purcell or CPMG echo train from a caller-supplied initial state and records its projection onto a supplied detection state. It applies a nominal `pi/2` excitation, samples the first half-echo, then repeats the refocusing `pi` pulse and full-echo acquisition for `parameters.nloops` loops. The implementation does not describe a vendor-specific Bruker acquisition, receiver dead time, or phase cycle; those are not part of this function's contract.

## Inputs and pulse preparation

`H`, `R`, and `K` are numeric matrices of equal size and are combined as `H + 1i*R + 1i*K`. The parameter structure supplies `rho0` (initial state), `coil` (detection state), `pulse_op` (pulse operator), `nloops` (positive integer loop count), `timestep` (positive scalar propagation step), and `npoints` (number of steps in a half-echo). For CPMG supply orthogonal spin-space generators, e.g. `pulse_op=Lx` and `refocus_op=Ly`. With longitudinal initial magnetisation the excitation puts the magnetisation along −y, so ideal y refocusing preserves the signed y signal. Omitting `refocus_op` retains Carr–Purcell behaviour: successive x pulses alternate that sign. The routine lifts each generator as for `pulse_op` with `kron(speye(parameters.spc_dim),parameters.pulse_op)`; `parameters.spc_dim` must therefore be present and consistent with the operator/state representation. The time step is in seconds.

## Output

`fid` is a row vector of coil-detected samples: the initial half-echo followed by the sampled echoes. The detection is the conjugate-transpose projection `parameters.coil' * trajectory`, so complex signal values are retained. The first refocusing pulse follows `npoints` dwells, with subsequent pulses separated by `2*npoints` dwells. Each interval includes its initial sample but excludes its endpoint, so a pulse time is sampled only after the pulse. The `(2*nloops+1)*npoints` samples start at zero and are spaced by `timestep`.

[Source page](https://spindynamics.org/wiki/index.php?title=cpmg.m)
