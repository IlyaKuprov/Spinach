# Simulation basics

## Contents

- [Loading Spinach](#loading-spinach)
- [The two rules that matter most](#the-two-rules-that-matter-most)
- [The canonical simulation](#the-canonical-simulation)
- [Units on input](#units-on-input)
- [Choosing the state space](#choosing-the-state-space)
- [Choosing the context](#choosing-the-context)
- [Propagation](#propagation)
- [Validating a simulation](#validating-a-simulation)

## Loading Spinach

`fix_path.m` in the repository root puts Spinach on the MATLAB path; run it
from the root directory. `fix_path()` resets the MATLAB path to default before
adding Spinach - the right call on a machine that may carry conflicting
toolboxes; `fix_path('add')` adds Spinach to the existing path;
`fix_path('remove')` takes it off again. It finishes with existential checks
and prints `Spinach is ready to run.` The idiom for unattended work:

```matlab
cd('<spinach-root>'); fix_path('add');
```

## The two rules that matter most

**1. Never invent physical parameters.** Spinach has a deliberate policy of never
guessing: there are no default values, and a missing input is an error rather
than an assumption. The same discipline applies to you. Chemical shifts,
couplings, g-tensors, and correlation times come from the literature, from
experiment, or from a quantum chemistry calculation - never from plausibility.
If a parameter is unavailable, say so instead of inventing a number.

**2. Start from the nearest example.** The `examples/` tree covers many
application areas, and almost every request resembles a shipped simulation.
Locating the closest example and adapting it is faster and far more reliable
than writing from scratch, because the example already encodes the
correct basis, context, assumptions, and processing chain for that physics.

```bash
ls examples/                               # browse application areas
grep -rl "hsqc" examples/ | head              # find by experiment
grep -rl "sys.isotopes={'E'" examples/ | head # find by system type
```

## The canonical simulation

Most conventional Spinach simulations follow the seven-part shape below. This is a real, working
liquid-state NMR simulation; the section comments are the house convention and
should be kept.

```matlab
% Magnetic induction, Tesla
sys.magnet=5.9;

% Isotopes and interactions
sys.isotopes={'1H','1H'};
inter.zeeman.scalar={1.0 1.5};
inter.coupling.scalar=cell(2,2);
inter.coupling.scalar{1,2}=7.0;

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Sequence parameters
parameters.spins={'1H'};
parameters.rho0=state(spin_system,'L+','1H');
parameters.coil=coil_state(spin_system,'L+','1H');
parameters.decouple={};
parameters.offset=300;
parameters.sweep=300;
parameters.npoints=1024;
parameters.zerofill=4096;
parameters.axis_units='Hz';
parameters.invert_axis=1;

% Simulation
fid=liquid(spin_system,@acquire,parameters,'nmr');

% Apodisation and Fourier transform
fid=apodisation(spin_system,fid,{{'exp',10}});
spectrum=fftshift(fft(fid,parameters.zerofill));

% Plotting
kfigure(); plot_1d(spin_system,real(spectrum),parameters);
```

The order is not negotiable. `create` absorbs and validates the physics,
`basis` chooses the state space, and only then do `state` and `operator`
mean anything, because they return objects expressed in that basis. Calling
`state` before `basis` is the single most common beginner error and produces
`basis set information is missing, run basis() before calling this function`.

Use `state` for preparation and `coil_state` for detection: in Liouville
space, `state` already weights each substance by its initial concentration.
For an operator X in a substance of Hilbert dimension d and concentration c,
the physical density contribution is cX/d. An actual population on a
q-dimensional subsystem needs q times the expansion of a unit-trace
projector; `singlet`, `triplet`, `four_spin_states`, and `zftrip` include
this factor. Use the bare projector for detection, not the prepared density.
This applies even when preparing and detecting the same operator, as in
the longitudinal `Lz` profile returned by `press_voxel_1d`.

On output, the frequency axis is `ft_axis(parameters.offset,parameters.sweep,
parameters.zerofill)` and runs in absolute frequency: after `fftshift(fft(...))`
of an `L+`-detected signal, the isolated proton Zeeman frequency is the shift
in ppm times the base frequency in MHz. Couplings split or shift transitions;
the window is centred at `parameters.offset`.
Query the base frequency from Spinach itself rather than external constants:
`[gamma,~]=spin('1H')` returns the magnetogyric ratio in rad/(s*T), so
`gamma*sys.magnet/(2e6*pi)` is the Hz-per-ppm conversion factor. In the
apodisation call, `{'exp',k}` multiplies the FID by `exp(-k*x)` with `x`
running from 0 to 1 across the FID, i.e. k e-folds of decay by the last
point. `kfigure` is an interactive figure helper; for unattended runs, plot
to an invisible figure and `print`, or skip plotting - see the headless
harness in `references/pitfalls.md`.

## Units on input

Getting these wrong produces a plausible spectrum that is quantitatively wrong,
which is far more dangerous than a crash. Spinach uses rad/s for Hamiltonian
frequencies. Do not multiply relaxation or reaction rates by 2π. Input units:

| Quantity | Field | Unit on input |
|---|---|---|
| Magnetic induction | `sys.magnet` | tesla |
| Nuclear chemical shift | `inter.zeeman.scalar/eigs/matrix` | ppm |
| Electron g-tensor | `inter.zeeman.*` for `'E'` spins | dimensionless g-value |
| All couplings (J, dipolar, hyperfine, quadrupolar, ZFS) | `inter.coupling.*` | hertz |
| Coordinates | `inter.coordinates` | angstrom |
| Correlation time | `inter.tau_c` | seconds |
| Temperature | `inter.temperature` | kelvin |
| Relaxation rates | `inter.r1_rates`, `inter.r2_rates` | s⁻¹ |
| Reaction rate constants | `inter.chem.reactions{n}.rate` | inverse seconds for first order; concentration^(1-m)/s for order m |
| Offsets, sweeps, J in sequences | `parameters.offset/sweep/J` | hertz |
| Euler angles | `inter.*.euler`, `parameters.orientation` | radians |
| Times | `parameters.tau`, `tmix`, `timestep` | seconds |
| Control power levels | `control.pwr_levels` | rad/s |

Two conversions catch people out: hyperfine couplings quoted in gauss need
`gauss2mhz(...)` followed by multiplication by `1e6` to convert its MHz output
to hertz, while couplings quoted in millitesla can use `mt2hz(...)` directly.
A coupling tensor entered as a matrix is still in hertz even when its
magnitude looks like a frequency in rad/s.

## Choosing the state space

`bas.formalism` chooses the mathematical space; `bas.approximation` chooses how
much of it to keep. Together they decide whether a simulation is feasible.

| `bas.formalism` | Use when |
|---|---|
| `sphten-liouv` | Liouville space in irreducible spherical tensors; required for Redfield and extended T1/T2 relaxation and the state-space restrictions described here. Other dissipators also support `zeeman-liouv`; check the chosen theory and context. |
| `zeeman-hilb` | Small systems needing exact Hilbert-space treatment; field-swept EPR; propagator inspection. |
| `zeeman-liouv` | Liouville space in the Zeeman basis; occasional diagnostic and dissipative work. |
| `zeeman-wavef` | Wavefunction (state-vector) dynamics; no relaxation. |

Only `bas.formalism` is a character vector at the top level. Supply every
other field as a cell array with one element per substance, for example
`bas.approximation={'none','none'}` for two substances. The table describes
the contents of cell `s` for substance `s`.

| `bas.approximation{s}` | Meaning |
|---|---|
| `none` | Complete basis. Correct by construction, but the state space grows as 4^N for spin-1/2 in Liouville space; practical to roughly ten spins. |
| `IK-0` | Keeps all states up to a given spin correlation order (`bas.inter_level`), irrespective of distance. |
| `IK-1` | Correlation order `bas.inter_level` on the coupling graph plus correlation order `bas.prox_level` on the proximity graph; needs `bas.connectivity`. The workhorse for large molecules. Spin-only: refuses systems with bosonic modes. |
| `IK-2` | Uses direct coupling connectivity with proximity subgraphs controlled by `bas.prox_level`; standard for strychnine-class organic molecules. Spin-only: refuses systems with bosonic modes. |
| `IK-DNP` | Tailored to electron-nuclear DNP systems. |
| `IK-SBS` | Spin-boson systems: separate correlation levels `bas.inter_level={[bb sb ss]}` on the boson-boson, spin-boson, and spin-spin coupling graphs; needs `bas.connectivity`; requires both spins and bosonic modes. |

`bas.connectivity{s}` is `'scalar_couplings'` or `'full_tensors'`. The filters
`bas.longitudinal` and `bas.projections` are physical approximations:
`bas.longitudinal` deletes transverse states on selected spins, while
`bas.projections` deletes total-coherence blocks that are not retained. Both
are cell arrays with one element per chemical substance (`{{'15N'}}` and
`{+1}` for a single substance), and subgraphs are generated separately for
each substance before the states are merged into one global basis. Use
them only when the initial state, pulse sequence, Hamiltonian, relaxation, and
observable cannot enter the discarded blocks. In proton acquisition with
coupled fluorines, the NMR Hamiltonian conserves total fluorine coherence
order but can exchange coherence between fluorines. Use
`bas.zero_quantum={{'19F'}}` to retain these opposite orders when starting
from proton magnetisation, as in the difluoroheptane examples.

Permutation symmetry via
`bas.sym_group` and `bas.sym_spins` factorises the problem into irreducible
representations and can be a large saving for methyl groups and symmetric
aromatics.

For a coherent bosonic mode in a single-substance Zeeman basis, choose the
number of levels `N` so that the Poisson probability of occupation `n>=N`
at mean `abs(alpha)^2` is negligible for the observable. Check the loss
reported by `coherent`, not the mode trace: the retained state is normalised
even when the cutoff discards substantial population.

## Choosing the context

The context supplies the physical setting: it builds the Hamiltonian,
relaxation and kinetics superoperators, performs any orientational or spatial
averaging, and calls your pulse sequence. All contexts share the signature
`answer=context(spin_system,@pulse_sequence,parameters,assumptions)`, except
`imaging` and `meshflow`, which take no assumptions argument.

| Context | Physical situation |
|---|---|
| `liquid` | Isotropic tumbling; no orientational averaging. |
| `crystal` | Single orientation, given by `parameters.orientation`. |
| `powder` | Static powder; averages over `parameters.grid`. |
| `singlerot` | Magic angle and other single-axis spinning, Fokker-Planck. |
| `doublerot` | Double rotation with two rotors. |
| `floquet` | Spinning treated by Floquet theory. |
| `gridfree` | Spinning and the stochastic Liouville equation without a grid. |
| `imaging` | Spatial dynamics with gradients, diffusion, and flow. |
| `meshflow` | Flow and reaction on an imported finite-element mesh. |

The `assumptions` string selects which terms survive the rotating-frame
treatment inside `hamiltonian`: `'nmr'`, `'esr'`, `'deer'`, `'deer-zz'`,
`'labframe'`, `'qnmr'`, `'cavity'`, `'spin-phonon'`, and the DNP variants
`'se_dnp_h+'`, `'se_dnp_h-'`, `'se_dnp_h0'`. Using `'nmr'` for an EPR problem silently discards the physics
you wanted.

Under `qnmr`, spin-half nuclei rotate at their isotope-specific carriers.
Only like spin-half nuclei retain flip-flop terms; unlike spin-half pairs
retain only the longitudinal product. Higher spins remain in the laboratory frame.

## Propagation

Spinach propagates with `exp(-1i*L*t)`, and the Liouvillian is assembled as

```matlab
L=H+1i*R+1i*K;
```

with `R` from `relaxation` and `K` from `kinetics`. The factors of `1i` are
not decoration: they make relaxation and chemical exchange dissipative rather
than oscillatory, and getting the sign wrong produces exponential growth.
Contexts do this for you; you only assemble `L` by hand when writing a pulse
sequence or bypassing the context system.

`evolution` is the general time-propagation routine, with output modes
`'final'`, `'trajectory'`, `'total'`, `'refocus'`, `'observable'`, and
`'multichannel'`. For very large systems where the propagator will not fit in
memory but the Liouvillian will, use `krylov`; `step` applies a matrix
exponential without forming it.

For successive spin-lock contacts, as in `frydman_pump_b`, request all
`N` steps of duration `T/N` for a contact lasting `T`. The Liouville
`'trajectory'` includes the input state in column one. Keep columns
`2:end` for post-step samples and pass the last state to the next pulse.

For a hard-wall wavepacket in `oscillator`, initialise both endpoint amplitudes
to zero. The kinetic stencil uses odd reflection across the
walls; it does not remove nonzero amplitudes supplied at the endpoints.

## Validating a simulation

A simulation that runs is not a simulation that is right. Before reporting a
result, check what physics says it must satisfy.

- Compare predicted transitions with measured peaks, allowing for linewidth,
  acquisition time, and FFT bin spacing. Here 7 Hz is not an integer multiple
  of 300/4096 Hz. Check J directly only for resolved first-order splittings;
  the g-value alone predicts the field at fixed microwave frequency only
  for pure electron Zeeman resonance.
- Are the invariants intact? Populations should be positive, the trace of a
  density matrix preserved where it must be, and the signal finite everywhere;
  a detected FID need not be monotonic or bounded by its initial magnitude
  when coherent transfer contributes.
- Does it converge? Increase the active basis restriction (`bas.inter_level{s}` and,
  when relevant, `bas.prox_level{s}` for `IK-1`; `bas.prox_level{s}` for `IK-2`),
  refine the grid, and halve the time step; a converged result stops moving.
  An unconverged simulation can look entirely reasonable.
- Does a limiting case reproduce a known answer? An isolated Zeeman spin gives
  one line. Equivalent spin-1/2 partners give Pascal's-triangle intensities
  in a resolved first-order multiplet. Compare a well-studied system with
  its published spectrum.

Run MATLAB non-interactively for unattended work, and require a unique success
marker at the end of the script rather than trusting exit status alone.

## Cluster expansion without a full-bath basis

For a finite spin bath, use `create` without a full-bath basis and call `[answer,diagnostics]=clexpn(spin_system,pulse_sequence,parameters,assumptions)`. Set `parameters.orientation` for one Euler triple in radians or `parameters.grid` for a native orientation quadrature.
