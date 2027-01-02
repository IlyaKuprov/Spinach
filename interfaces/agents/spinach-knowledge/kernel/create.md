# kernel/create.m

Source: [kernel/create.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/create.m)
Wiki: [Spin Dynamics Wiki: create.m](https://spindynamics.org/wiki/index.php?title=create.m)

- Signature: `spin_system=create(sys,inter)`

## Purpose and inputs

The kernel entry point constructs the `spin_system` object used by the rest of Spinach. It validates and absorbs system and interaction specifications, then reports diagnostics.

- `sys` — spin-system and instrument specification structure. The source requires isotope labels and a scalar magnet field; consult the Spin System Specification section of the manual for the complete input specification.
- `inter` — interaction specification structure. It may be omitted; the executable code then uses an empty scalar structure before installing the single-substance defaults and validating input.
- `spin_system` — assembled system object, including system, component, interaction, chemistry, and relaxation data. For `N=numel(sys.isotopes)`, the coupling inputs are `N-by-N` cell arrays. The compiled `spin_system.inter.coupling.matrix` is a three-column cell array with one `{from,to,tensor}` row per retained ordered pair and a `3x3` tensor in the third column.

For dipolar imaging, `inter.magnetisation` is a signed equilibrium density in A/m for each isotope-list site. It is stored in `spin_system.inter.magnetisation`; it neither rescales chemical populations nor supplies a receive coil.

## Assembly in execution order

1. Startup checks and configuration establish output and scratch destinations, run the available validation hooks, configure tolerances and enabled features, and prepare parallel/cache/GPU-related settings when requested.
2. Particle metadata is absorbed: isotope labels and particle count, spin versus bosonic-mode classification, multiplicities, gyromagnetic ratios, magnet field, and base frequencies `-gamma*magnet`.
3. Optional bosonic-mode specifications populate per-mode frequency, carrier, anharmonicity, damping, thermal occupation, and dephasing data, then pair-coupling and modulation data. If modes are present without mode interaction data, the source reports that zero couplings are assumed.
4. One-particle magnetic terms are assembled from susceptibility contributions (each point-dipole paramagnetic shift tensor `D*chi` from `xyz2pms` is added transposed, because Spinach applies Zeeman tensors as `B*Z*S`) and the supplied Zeeman eigenvalue/Euler-angle, matrix, or scalar forms; electron g-tensors and nuclear ppm shifts are converted using the base frequencies. Giant-spin coefficients are absorbed where present.
5. Chemistry, concentrations, exchange/flux settings, and order matrices are absorbed, with defaults where the source specifies them.
6. Coordinates and optional periodic-boundary vectors are absorbed and passed to `dipolar` for dipolar couplings. `spin_system.inter.proximity` stores `{from,to,displacements}` rows, grouping the retained image displacement vectors by ordered pair. Without coordinates, point-dipolar interactions are zero and the proximity table is `cell(0,3)`. User-specified pair couplings are then added.
7. Relaxation and radical-pair recombination specifications are absorbed and reported.
8. The final `inter.ignore` processing drops the listed coupling tensors, and leftover unparsed `sys` fields are reported as an error.

## Couplings, decoupling, and guards

`inter.ignore` is specifically a coupling drop list: for each listed pair `create` deletes rows keyed by either `(i,j)` or `(j,i)` after assembly. Distinct off-site exclusions are retained as a sorted two-column list in `spin_system.inter.coupling.excluded`, with the smaller physical index first. This field is absent when there are no such pairs. Analytical Hahn uses it to avoid regenerating excluded dipoles from coordinates. It is independent of the directed `strength` rows rebuilt by `assume`. It does not remove spins or other interaction families. Exactly zero assembled pair tensors are cleared even at zero cutoff; nonzero assembled tensors are cleared if their norm is strictly below the configured cutoff; couplings involving multiplicity-one ghost spins are also cleared. A populated coupling between different chemical subsystems is rejected with `Spinach:create:crossSubstanceCoupling`.

Field validation is delegated substantially to `grumble` and the helper routines. The source checks the required isotope/magnet inputs and applies field-specific checks for modes, tensors, coordinates and periodic boundaries, chemistry, relaxation, recombination, and ignore-pair indices. In particular, damped bosonic modes require an explicit `inter.temperature`; bosonic particle combinations are restricted for mode couplings and modulation; and an unconsumed system option is an error. This function assembles the model specification; it does not solve an eigenfield problem or compute numerical derivatives.

## Units and conventions

The magnet field is in tesla; coordinates and periodic translations are in ångströms; temperatures are in kelvin; mode lifetimes, mode `T2` values, and correlation times are in seconds. Frequency-specified mode frequencies, carriers, anharmonicities, mode couplings and modulation terms, giant-spin coefficients, and user spin couplings are multiplied by `2*pi` on absorption. The coupling cutoff is applied to input coupling magnitudes in Hz. Mode lifetime damping is `1/lifetime`, linewidth damping is `2*pi*linewidth`, and Q-factor damping uses physical angular frequency divided by Q. Nuclear shifts are specified in ppm; electron Zeeman tensors use g-tensor units; absorbed Zeeman matrices are in angular-frequency units. The source reports relaxation and recombination rates in Hz. Consult the source-specific field validation for each interaction family's allowed forms.

For bosonic modes, `inter.modes.carriers` declares the laboratory rotating-frame frequency used by `inter.modes.frqs`; those declared frequencies are detunings and may be negative. Thermal occupation uses the physical frequency: carrier plus detuning when a positive carrier is specified, otherwise the absolute declared frequency. Use `nbar=1/expm1(h*nu/(k*T))` for positive temperature and physical mode frequency `nu` in Hz to avoid cancellation for small level splittings. The mode pure-dephasing rate is `1/T2-kappa*(1+2*nbar)/2`, with amplitude-damping rate `kappa` and thermal occupation `nbar`; the source checks that the resulting pure-dephasing contribution is physically non-negative. Bosonic-mode quadratures use `(a+a')/sqrt(2)` in both `inter.modes.longitudinal` and the modulation channels.

## Call syntax

The source gives the call syntax `spin_system=create(sys,inter)`; when there are no interaction specifications, `create(sys)` is also accepted by the executable code.

Zero track elimination is off by default. Add `'zte'` to `sys.enable` to opt in; `'zte'` is no longer accepted in `sys.disable`. Paranoia overrides the opt-in and leaves ZTE off.

## Substance defaults

If both `inter.chem.parts` and `inter.chem.reactions` are absent, all spins form a single block. A single substance defaults to concentration 1. Empty parts are accepted as spin-free substances; non-empty parts must be numeric vectors, and spin lists are sorted in the compiled object. Chemistry summaries and reaction reporting format column memberships without changing stored inputs. Basis settings are supplied subsequently to `basis`, which validates their per-substance cell cardinality.

## Explicit reaction records

`inter.chem` accepts `parts`, `concs`, and `reactions`. Supplying `inter.chem.reactions`, even as `{}`, requires explicit `inter.chem.parts`. Each reaction is a scalar structure with row-vector `reactants` and `products`, a two-column global-spin `matching` table, and a finite non-negative scalar `rate` or time function handle. Repeated substance indices encode stoichiometry; empty products encode untracked loss. Matched spins must belong to the declared sides, have identical isotopes, and appear at most once per matching column. Unmatched source spins are traced out and unmatched product spins arrive unpolarised when the generator is compiled.

`closure` is `additive` by default or `product`. Optional selectors apply to a single first-order reactant: a named singlet/triplet (including Jones–Hore channel variants) with two distinct electron indices, or a pair of finite square product superoperators of equal size. Their basis dimensions are resolved by generator compilation, not by create. Legacy `rates`, `rp_theory`, `rp_rates`, and `rp_electrons` inputs raise `Spinach:create:retiredChemistry` naming the replacement record format.

The original paired `inter.flux_rate`/`flux_type` inputs remain supported. Matrix entry `(from,to)` gives a directed spin flux in Hz and must be a finite real two-dimensional square matrix; type is `intramolecular` or `intermolecular`. These inputs contribute through relaxation in `sphten-liouv`, independently of reaction records. Creation reports their nonzero rates and type only when `'flux'` is explicitly selected in `inter.relaxation`; inactive inputs produce no flux summary.

Concentrations must be a finite, real, non-negative vector with one entry per substance, including spin-free substances. Zero concentrations are valid.

## Explicit NZ evaluation point

`inter.nz_shift` must be an explicit finite scalar with non-negative real part. The former `'chem'` request is rejected by `create`: a general reaction network does not specify a unique scalar lifetime. For a legacy exponential radical-pair model use the summed channel rates; for the legacy Haberkorn/Jones–Hore scalar approximation use half their sum, stating that approximation explicitly in the example. `relaxation` uses the supplied scalar without reading retired radical-pair fields.

## GPU allocation caching

With GPU arithmetic enabled, `create` sets the selected GPU's `CachePolicy` to `minimum` on the client and every pool worker. This applies even when `hygiene` is disabled and limits retained allocation-cache blocks across experiments and powder orientations. The cache-policy assignment does not reset live GPU arrays; the existing optional hygiene reset remains separate. Selecting or resetting a device afterwards restores MATLAB's default policy, so call `create` again to reapply it.

## ValueStore cache preservation

When reusing a parallel pool, `create` preserves its entire ValueStore if at least one of `op_cache`, `ham_cache`, or `prop_cache` remains enabled after `tolerances` runs. Otherwise it removes every key, including unrelated entries. The `paranoia` switch disables all three caches even when explicitly requested.

## Client start-up side effects

On the client, and not on parallel workers, `create` closes every open file with `fclose('all')` at the start of the call, and later reseeds the random number generator with `rng('shuffle')`. A file identifier obtained before the call is invalid afterwards: open log and result files after `create`, or accumulate the text in memory and write it at the end. Every call reseeds from the clock, so a script that needs reproducible random numbers must set its seed after the last `create` call.

## Parallel pool ownership

`create` owns the parallel pool on the client. Without `sys.parallel`, the request is a local `processes` pool with `feature('numcores')-1` workers, and at least one. A running pool counts as a Spinach pool when its job storage location is a Spinach job directory in the current scratch directory; any other running pool is deleted with the report `found a non-Spinach parallel pool, destroying...`.

A reused pool retains its existing `JobStorageLocation` in `spin_system.sys.job_dir`; only new pools allocate a `spinach_job_*` directory. A running Spinach pool is reused as it is: its profile and worker count replace the `sys.parallel` request of the new call, its idle timeout is disabled, and the report reads `a running Spinach parallel pool found:` followed by the profile, the job identifier, and `worker processes`. Otherwise a new pool is started with its job storage in the job directory. The `workers requested` report line is printed before the count is capped at the `NumWorkers` limit of the cluster profile, so the pool that MATLAB starts can be smaller than that line says. Each worker gets `floor(feature('numcores')/nworkers)` computational threads, and at least one; with `'greedy'` enabled every worker may use all cores.

On Windows R2026b, local process workers can become confined to one processor group after sparse matrix multiplication. The workaround is off by default. On an affected installation, place the MathWorks Support file `setAffinityProperties.p` in `kernel/undocs/` and add `'affix'` to `sys.enable` before starting a fresh local process pool. With this switch, every new pool calls the helper on the client immediately before and after `parpool`, without checking the platform, release, profile, or helper location. Reused pools are unaffected. If `parpool` throws, run `setAffinityProperties("off")` on the client before continuing.

After either route, the `warning` state of the client is replayed on every worker, so a warning switched off on the client before `create` is also off in the pool.

## MATLAB release maintenance

Use current patched R2026b or later. Pool startup uses MATLAB’s default port settings; no historical Windows port-range workaround is applied.

Point-to-point flux inputs are inter.flux_rate and inter.flux_type, stored under spin_system.rlx. Their presence does not automatically select flux relaxation: include 'flux' in inter.relaxation to activate the contribution.

Compiles dipolar, eigenvalue/Euler, Cartesian, and scalar contributions in that order into one tensor per ordered pair. A diagonal key is a quadratic coupling; opposite keys remain distinct. User-supplied square cell arrays are consumed a column at a time.

The square flux and Weizmann dipolar-rate inputs compile to nonzero `{from,to,value}` rows in `spin_system.rlx`, sorted by destination then source. The SRFK input cell array compiles to the same layout, retaining every nonempty depth (including an explicitly specified zero). An absent or empty compiled table is `cell(0,3)`. Flux rates do not automatically select flux relaxation: include `'flux'` in `inter.relaxation` to activate the contribution.
The six compiled mode pair channels are ordered cell records `{from,to,value}`, sorted by the second index and then the first. Coupling modulation stores spin-pair tensor records at each derivative order; field modulation retains a particle-indexed row of vectors.
