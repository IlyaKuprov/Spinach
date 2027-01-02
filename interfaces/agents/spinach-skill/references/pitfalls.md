# Failure modes and diagnostics

## Contents

- [Crash catalogue](#crash-catalogue)
- [Silent wrong-result traps](#silent-wrong-result-traps)
- [Scaling and memory](#scaling-and-memory)
- [The headless validation harness](#the-headless-validation-harness)
- [What counts as evidence that a simulation is right](#what-counts-as-evidence-that-a-simulation-is-right)

Almost every kernel function has a `grumble()` input checker that stops with a
specific message, and the no-defaults policy means a missing physical input is
an error, not a guess. Crashes are therefore usually self-explanatory once the
message is matched to its cause. The dangerous failures are the silent ones -
a simulation that runs to completion and produces a plausible but wrong
spectrum. This file covers both, ordered by how often a newcomer hits them,
then scaling and memory, then the recommended validation procedure.

## Crash catalogue

### Calling things in the wrong order

```
basis set information is missing, run basis() before calling this function.
```

The most common beginner error. `state`, `operator`, `superop`, and
`hamiltonian` all return objects expressed in the current basis and refuse to
run before `basis()` has been called. The fix is always the same ordering:
`create` → `basis` → everything else. The related `assumption information is
missing, run assume() before calling this function.` means `assume()` was
skipped; contexts call it internally, so it only appears when bypassing the
context layer.

```
Never run Matlab in script mode. All your variables persist, and
there will be no end to confusion. Add a [function ... end] block.
```

`create` refuses to run from the interactive prompt because stale workspace
variables (an old `inter` with leftover fields) are a classic source of
irreproducible behaviour. Put the simulation in a `function ... end` block,
or run it as a script file under `matlab -batch`.

```
paths have not been correctly set - please follow installation
instructions (make sure you had included the subdirectories).
```

Run `fix_path('add')` from the Spinach root (or add the kernel subdirectories
per the installation instructions) before calling `create`.

### Cell array dimensions

```
both dimensions of inter.coupling.scalar array must match the number of spins.
```

MATLAB grows cell arrays to the smallest size that fits the assigned index, so
`inter.coupling.scalar{1,2}=7.0` alone creates a 1×2 cell, not N×N. Either
preallocate with `inter.coupling.scalar=cell(N,N);` or assign the corner
element (`inter.coupling.scalar{N,N}=0;`) so the array reaches full size. The
same N×N requirement applies to `inter.coupling.matrix` and
`inter.coupling.eigs`; the 1×N requirement applies to `inter.zeeman.scalar`,
`inter.zeeman.matrix`, `inter.coordinates`, and the per-spin relaxation rate
arrays, each with its own exactly-worded message.

### Missing required fields

`create` and the contexts demand every physical input explicitly:

| Message | Fix |
|---|---|
| `sys.isotopes subfield must be present.` | Supply the isotope list; it defines N for everything else. |
| `magnet induction must be specified in sys.magnet varaible.` | Set `sys.magnet` in tesla (the typo is in the source; quote when grepping). |
| `working spins must be specified in parameters.spins field.` | Set `parameters.spins={'1H'}` (or the relevant channel list). |
| `sweep width should be specified in parameters.sweep variable.` | Set `parameters.sweep` in Hz. |
| `number of points should be specified in parameters.npoints variable.` | Set `parameters.npoints`. |
| `initial state must be specified in parameters.rho0 variable.` | Build with `state()` after `basis()`. |
| `detection state must be specified in parameters.coil variable.` | Build with `coil_state()` after `basis()`; `state()` already weights the initial Liouville state by concentration. |
| `spherical averaging grid must be specified in parameters.grid variable.` | Powder context only; e.g. `parameters.grid='rep_2ang_6400pts_sph'`. |
| `list of decoupled spins (or an empty cell array) should be supplied in parameters.decouple variable.` | Set `parameters.decouple={}` when calling `acquire` directly; contexts default it with a logged warning. |
| `transition moment tolerance must be specified in parameters.tm_tol variable.` | `fieldsweep` also needs `rspt_order` and `int_tol`; copy values from the nearest example. |
| Missing narrow powder line in `fieldsweep` | Refine the initial orientation grid as well as `int_tol`. When all corners and edge midpoints are empty, `voitlander` checks the face centre, but a small off-centre resonance can still go unsampled. |

When a required-field error surfaces from deep in the call stack, the fastest
fix is to diff your `parameters` structure against the nearest working
example rather than reading the whole stack.

### Basis specification

```
a supported bas.formalism string is required.
bas.approximation must be a cell array with one element per chemical substance.
unrecognized approximation - see the basis preparation section of the manual.
```

Use a character vector for `bas.formalism`. Every other basis field is a cell
array with one entry per substance, even for one substance, for example
`bas.approximation={'IK-1'}`, `bas.inter_level={4}`, `bas.prox_level={3}`,
and `bas.connectivity={'scalar_couplings'}`. The following rules apply within
each substance:

| Message | Meaning |
|---|---|
| `connectivity tracing depth must be specified in bas.inter_level variable.` | IK-0, IK-1, IK-DNP, and IK-SBS need `bas.inter_level` (IK-DNP and IK-SBS as a 1x3 vector); IK-2 does not use it. |
| `connectivity type must be specified in bas.connectivity variable.` | IK-1/2 and IK-SBS need `'scalar_couplings'` or `'full_tensors'`. |
| `proximity tracing depth must be specified in bas.prox_level variable.` | IK-1/2 need `bas.prox_level`. |
| `bas.inter_level is only applicable to IK-0,1,2,DNP,SBS basis sets.` | Do not set IK fields with `bas.approximation={'none'}`; the same rule exists for `bas.prox_level` (IK-1/2 only) and `bas.connectivity` (IK-1/2 and IK-SBS only). |
| `bas.approximation should be set to 'none' in zeeman-hilb formalism.` | Hilbert space is always complete. |
| `IK-DNP approximation requires both electrons and nuclei.` | IK-DNP is for electron-nuclear systems only. |
| `IK-1 and IK-2 basis sets are for spin-only systems, use IK-SBS when bosonic modes are present.` | Any `C`, `V`, or `T` particle in `sys.isotopes` rules out IK-1 and IK-2; use IK-SBS or `none`. |
| `bas.inter_level(1) cannot exceed the number of bosonic modes in the system.` | IK-SBS needs bosonic modes (`C`, `V`, `T` particles) as well as spins; the three levels are bounded by the numbers of modes, particles, and spins respectively. |
| `multiplicities above 16 are not supported by sphten-liouv formalism.` | Very high spins need a different formalism. |

### Formalism and approximation mismatches

Several features exist only in Liouville space, most only in `sphten-liouv`;
picking `zeeman-hilb` or `zeeman-wavef` for convenience and then asking for
relaxation is a frequent dead end:

```
Redfield relaxation theory is only available for sphten-liouv formalism.
extended T1,T2 relaxation theory is only available for sphten-liouv formalism.
analytical decoupling is only available for sphten-liouv, zeeman-liouv, and zeeman-hilb formalisms.
chemical reaction modelling is only available for sphten-liouv formalism.
bas.projections option is only available for sphten-liouv formalism.
```

(Lindblad, Nottingham, Weizmann, SRFK, SRSK relaxation and IME thermalisation
are refused outside Liouville space with parallel wording; the `kite` and
`secular` values of `inter.rlx_keep` are also `sphten-liouv` only.) The
fix is to move to `sphten-liouv`, which is the correct default anyway.

### Relaxation setup

Requesting a relaxation theory pulls in its own required fields:

| Message | Fix |
|---|---|
| `correlation time(s) must be specified with Redfield theory.` | Set `inter.tau_c` in seconds. |
| `relaxation superoperator term retention policy must be specified in inter.rlx_keep field.` | `'diagonal'`, `'kite'`, `'secular'`, or `'labframe'`. |
| `relaxation destination must be specified in inter.equilibrium variable.` | `'zero'`, `'IME'`, or `'dibari'`. |
| `inter.temperature is required when relaxation has a target.` | Set the temperature in kelvin. |
| `R1 and R2 rates must be specified with extended T1,T2 relaxation theory.` | Set `inter.r1_rates`, `inter.r2_rates` in Hz. |
| `inter.r1_rates may only be specified with T1,T2 relaxation theory.` | Add `'t1_t2'` to `inter.relaxation`, or remove the field; the same rule exists for `inter.r2_rates`. |

Physics-guard errors in the same area mean the model is invalid, not that a
field is missing: `T1,2>>tau_c validity condition violation in Redfield
theory` (outside the Redfield validity regime); `Lindblad relaxation theory
forbids R2 < 0.5*R1 on thermodynamic grounds.` (hard bound on input rates);
`numerical accuracy issues, temperature too low - switch to Hilbert space.`
(Liouville-space thermal state underflows at very low temperature).

### State and spin specification

`physically impossible state requested in opspec.` means that the requested
operator is incompatible with the spin multiplicity. For `spins and operators
cell arrays should have the same number of elements.`, pair each operator
with its spin. For `parameters.spins refers to a spin that is not present in
the system.`, check the isotope labels.

Spin indices always refer to positions in `sys.isotopes`. After importing a
system (from `g2spinach` or similar), print `sys.isotopes` and confirm which
index is which before writing index-based parameters - a spin list pointing
at the wrong index runs cleanly and computes the wrong experiment.

### Chemical kinetics

For a single spin-independent drain, the common rate cancels in the ratio
of integrated singlet to total flux. Do not apply a half-rate lifetime
shift from a selective reaction to this readout.

In exchange simulations each chemical species is a separate spin system:
`couplings detected between spins in different chemical species.` means the
coupling arrays connect spins across species, and `concentrations
(inter.chem.concs) must be provided.` means the required concentrations are
missing.

## Silent wrong-result traps

These produce a finished, plausible-looking spectrum. Check for them by
construction, not by inspection of the output alone.

**Unit mistakes.** Chemical shifts are ppm, all couplings are Hz, Euler angles
are radians, times are seconds (full table in the main skill file). Classic
slips: a shift entered in Hz into `inter.zeeman.scalar`; a hyperfine coupling
in gauss passed through `gauss2mhz` without converting its MHz output to Hz, or
a millitesla value not converted with `mt2hz`; degrees instead of radians in
Euler angles, which distorts powder patterns smoothly - no crash, wrong
lineshape.

**Basis projection.** In a restricted spherical tensor basis, `state()` and
`coil_state()` silently omit components outside the basis. The result can
even be zero. Check the retained components against a less restricted basis,
especially after limiting correlation order or coherence projections.
For two deuterons in an otherwise complete basis, `bas.projections={0}`
retains all nine `deut_pair()` populations but removes the single-quantum
coherences. Unlike `options.dephasing=1`, it keeps products with opposite
nonzero local projections. Each population has the host concentration as its
trace, with maximally mixed spectators. Average the nine populations to
recover the host unit state, or average the singlet and five quintet
populations for unpolarised ortho-D2.

**Doubled couplings.** `create` adds `inter.coupling.scalar{i,j}` and
`inter.coupling.scalar{j,i}` independently into the coupling matrix.
Specifying the same coupling in both triangles doubles it. Enter each coupling
once; import scripts that fill both directions must halve the values.

**Wrong assumptions string.** For an electron-nuclear pair, `'nmr'` retains
secular electron Zeeman offsets and longitudinal (zz) hyperfine coupling,
but drops transverse hyperfine terms. Use `'labframe'` when the rotating-frame
approximation is inappropriate. Check the retained terms in the log against
the intended physics.

**Sign of the Liouvillian.** The convention is `L=H+1i*R+1i*K` propagated as
`exp(-1i*L*t)`. Flipping either sign turns dissipation into exponential
growth. Symptom: a FID whose magnitude grows with time, or relaxation that
heats instead of cools. Contexts get this right; hand-assembled Liouvillians
in custom sequences are where it goes wrong.

**Aliasing.** In each sampled dimension, check that all observable transition
frequencies relative to the carrier lie in `[-sweep/2,sweep/2)`. Include
splittings, not just the logged Zeeman offsets. Complex sampling wraps
out-of-window frequencies modulo the sweep width.

**Warnings that are really defaults.** Spinach logs `WARNING` lines whenever
it assumes something: `WARNING - spin temperature not specified, assuming 298
Kelvin`, `WARNING - no relaxation theory specified`, `WARNING - no coordinates
given, point dipolar interactions assumed to be zero.` Missing coordinates
disable automatic point-dipole generation, but explicit coupling tensors
can still contain dipolar interactions. Check `inter.coupling.matrix` and
`inter.coupling.eigs` before concluding otherwise. Grep the log for `WARNING`
and justify every line.

**Axis conventions in plotting.** `plot_1d` defaults `parameters.axis_units`
to `'ppm'` and `parameters.invert_axis` to the NMR tradition (axis reversed)
when unset, and logs that it did. A mirrored spectrum, or peaks at the
negatives of the expected shifts, is usually an axis convention mismatch, not
a physics error - fix the plot parameters before touching the simulation.

**Unconverged results.** An insufficient `bas.inter_level`, a too-coarse powder
grid, or a too-long timestep does not crash; it produces a smooth, wrong
spectrum (missing multiplet components, distorted powder lineshapes, phase
errors). Convergence is established by refinement, never by appearance - see
the validation procedure below.

For small non-diagonal sparse GPU generators, use `propagator` rather than calling MATLAB `expm` directly. The small-matrix path uses full storage on the device.

Disabling `clean-up` or setting `prop_chop=0` leaves Taylor terms unrounded; `propagator()` then checks numerical nonzeros so that explicitly stored sparse zeros do not prevent termination. This does not enable an approximation tolerance for the unrounded series.

With `prop_cache`, `propagator()` separates cache entries by cleanup, storage-threshold, and GPU policy as well as generator, timestep, and chop tolerance; changing those settings within a pool cannot retrieve an entry built under a different policy.

## Scaling and memory

For a polyadic operator `P`, adding or subtracting a numeric scalar shifts
**every entry** after any prefix and suffix, without forming a dense constant
matrix. To shift only the diagonal of a square operator, use
`P+opium(size(P,1),shift)` instead.

The Liouville-space dimension grows as 4^N for N spin-1/2 particles (2^N in
Hilbert space). A complete `sphten-liouv` basis is practical to roughly ten
spins; beyond that, the basis restriction is the tool, not a bigger machine:

- `IK-1` and `IK-2` suit large organic molecules. For substance `s`,
  converge `IK-1` by incrementing `bas.inter_level{s}`
  and, when relevant, `bas.prox_level{s}`. For `IK-2`, only the latter
  controls the proximity depth; increase it until the spectrum stops changing.
- `bas.longitudinal` and `bas.projections` are physical approximations, not
  free reductions: the former deletes transverse states on selected spins,
  while the latter deletes total-coherence blocks that are not retained. Use
  them only when the initial state, pulse sequence, Hamiltonian, relaxation,
  and observable cannot enter the discarded blocks, and validate against an
  unfiltered basis when practical.
- `bas.sym_group`/`bas.sym_spins` exploit permutation symmetry - large
  savings for methyl groups and symmetric aromatics where the context supports
  them. In `sphten-liouv`, each longitudinal and zero-quantum selection
  must cover complete symmetry orbits. Manual subgraphs must include their
  exchanged partners. Check that connectivity cut-offs do not split equivalent edges.
  `imaging` rejects symmetry groups; do not carry this setting blindly
  from a liquid-state example into spatially resolved simulations.

At run time path tracing can reduce the active dimension further. Zero-track
elimination is opt-in: add `'zte'` to `sys.enable` to activate it, and omit
it to leave that reduction off. Enable it only for examples whose actual
propagation path reaches Liouville-space trajectory reduction. Hilbert-space
symmetry reduction, direct `step` or `krylov` propagation, polyadic generators,
and `trajlevel`-disabled calculations do not use ZTE. A shaped-pulse call alone
is insufficient: its selected method must reach `evolution`, or a subsequent
acquisition must do so. Path tracing and symmetry can be disabled
with `sys.disable={'pt','symmetry'}` for debugging, potentially at a large cost.

Horizontal wavefunction and Liouville-state stacks are screened using their
actual columns; enabled ZTE retains the union of their populated coordinates.
ZTE propagates columns in bounded batches and scales each separately, so weak
columns above the effective cutoff are not judged against another column's scale.
For Zeeman densities the irrep, path-tracing, and zero-track cutoffs used during
evolution account for the reciprocal Hilbert dimension: the strictest block
(largest dimension) sets the common scale. State rounding follows this scale,
but coil rounding does not. These are still absolute cutoffs: check weak
signals against tighter tolerances before concluding that a pathway is absent.

Matrices switch to sparse algebra automatically, and above a state-space
dimension of 10000 (a tunable tolerance) Spinach uses Krylov propagation
rather than forming the propagator. When writing custom sequences for large
systems, use `krylov` or `step` - both apply the action of the matrix
exponential without materialising `expm(-1i*L*dt)`, which is what exhausts
memory first. GPU arithmetic is enabled with `sys.enable={'gpu'}`.
Powder-grid cost is linear in the number of orientations and parallelises
over the pool that `create` starts.

## The headless validation harness

Run every unattended simulation through this pattern:

1. Write a self-contained script that sets the path explicitly, runs the
   simulation, prints machine-checkable invariants, and ends with a unique
   success marker that appears nowhere else:

   ```matlab
   cd('/path/to/Spinach'); fix_path('add');
   % ... simulation ...
   fprintf('FID length: %d\n',numel(fid));
   fprintf('FID max abs: %.6e\n',max(abs(fid)));
   fprintf('FID finite: %d\n',all(isfinite(fid(:))));
   assert(all(isfinite(fid(:))),'Non-finite FID');
   disp('SPINACH_SMOKE_OK');
   ```

2. Run it non-interactively and capture everything:

   ```bash
   matlab -batch "run('/path/to/probe.m')" > probe.log 2>&1
   ```

3. Require a successful exit, the unique marker in the log, and no error
   text. Failed invariants must abort the script before the marker; printing
   a false value is not enough.

4. Read the log as physics, not as noise. Spinach narrates the entire
   construction: every Zeeman and coupling tensor with its trace and
   anisotropy norms, the assumption set actually applied, every Hamiltonian
   term with its coefficient in Hz, the basis dimension before and after
   reduction, and every `WARNING` default. Most silent wrong-result traps
   above are visible in this narration before the spectrum is ever plotted.

`create` closes every open file on the client and reseeds the random number
generator from the clock. Open log and result files after `create`, or write
them at the end of the script; a file identifier obtained earlier is no
longer valid. Set a reproducibility seed after the last `create` call.

If the script must plot, headless rendering needs
`set(0,'DefaultFigureVisible','off')`, `opengl('save','software')`, and
`QT_QPA_PLATFORM=offscreen`; a crash inside figure creation under `-batch` is
an environment problem, not a Spinach one. For non-plotting runs, `-nojvm`
is faster.

## What counts as evidence that a simulation is right

The four checks from the main skill file, as concrete procedures:

**1. Positions match theory.** Predict the observable transitions before
looking at the spectrum. For an isolated proton, multiply the shift in ppm
by the base frequency in MHz to get the offset in Hz. A resolved first-order
doublet has separation `abs(J)`; only for pure electron Zeeman resonance
does the effective g-value alone set the field at a given microwave frequency.
Compare numerically using tolerances that account for linewidth, acquisition
time, and FFT bin spacing. Logged Zeeman terms are not multiplet positions.

For field-dependent Hilbert-space populations in `eigenfields`, supply `parameters.rho0` as a function of field and Euler angles. Spinach evaluates it at resonance even if the eigenvectors are constant: a narrow polarisation peak can fall between field knots.

**2. Invariants are intact.** `all(isfinite(fid(:)))` must be true. A detected FID
is not generally monotonic: coherent transfer, J modulation, echoes, and an
observable initially orthogonal to the state can make its magnitude grow even
with dissipative relaxation. Require bounded or monotonic decay only when the
specific dynamics guarantee it; thermal states must have positive populations,
and trace-preserving evolution must conserve the density matrix trace.
Assert the applicable checks before printing the success marker.

**3. The result is converged.** Rerun with the active basis restriction
parameter incremented (`bas.inter_level{s}` for `IK-1`, `bas.prox_level{s}` for `IK-2`),
the powder grid one rank finer, and the time step halved, one factor at a time,
and compare spectra numerically - `norm(s1-s2)/norm(s1)` below a stated
tolerance, not "looks the same". A converged result stops moving under
refinement; an unconverged one can look entirely reasonable.

In Hilbert-space `eigenfields`, `pp_tol` controls interpolation, not whether a near miss counts as a resonance. At a stationary gap distinguish a single tangent field from two nearby crossings; a vanishing gap slope gives a singular sweep Jacobian. At finite perturbation order, use the refined gap extremum to identify contact, not the slope inferred from approximate eigenvectors. The resulting infinite weight is excluded by `voitlander`.

**4. A limiting case reproduces a known answer.** An isolated Zeeman spin
gives one line at its offset. Removing J collapses a multiplet if J is its
only splitting. Expect Pascal's-triangle intensities for a resolved first-order
multiplet split by equivalent spin-1/2 partners. Run the nearest `examples/` file unchanged first
and confirm its documented output, then introduce changes one at a time -
when something breaks, the cause is in the last change.

A simulation is trustworthy when all four hold and every `WARNING` line in the
log is accounted for. Anything less is a run, not a result.

When a physical Hamiltonian is assembled from rotated tensor terms, remove roundoff skew before passing it to an exact-Hermiticity check such as `rotframe` or `eigenfields`. Do not project individual Fourier harmonics: their adjoints can belong to a different harmonic.
