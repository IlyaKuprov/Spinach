# Instructions for Artificial Intelligence Agents

Spinach is a spin dynamics library for MATLAB R2026b or later, with a small number of C++/CUDA MEX routines. The same conventions apply to kernel development, magnetic resonance experiments, imaging, optimal control, and their examples.

## Before designing a change

- Use the [architecture map](interfaces/agents/spinach-arch/architecture.json) to locate the owner, then read the closest *shipped* analogue, not just the proposed algorithm. Trace one example through the constructor, context, experiment, and kernel calls that actually do the work; read their headers, implementations, and relevant tests. For a utility or importer, trace its real caller instead. Check the MATLAB manual and the Spinach knowledge base. If the requested capability already exists, tell the user before proceeding; call or extend it rather than starting a second implementation. Verify that every function you call exists.
- Establish the physical meaning, units, assumptions, and expected result before editing. Work to the requested scope; ask when a material choice remains unclear. Do not invent options, facts, or results, write placeholders, or make unrelated cosmetic changes.
- Before rewriting code, documentation, the agent skill, or the knowledge base, run an information-preservation gate: compare old and proposed content, identify what could be lost, and do not remove substantial code, documentation, or useful records without explicit approval. Physically and mathematically correct code takes precedence over conflicting documentation.

## Architecture: put each quantity and operation in its existing home

- **Describe the system once.** Supply physical data in `sys` and `inter`, and basis choices in `bas`. After `create` and `basis`, read the constructed fields of `spin_system`; do not carry a second copy of isotopes, coordinates, couplings, or basis metadata. A constructor that adds a reusable model returns the updated `spin_system`, as `optimcon` does for `control`. Do not introduce a sibling “system”, capability registry, or options object to describe the same calculation.
- **Keep experiment settings separate.** Pass channels, pulses, offsets, sweep dimensions, detection choices, and context requests (`parameters.needs`) in `parameters`; do not freeze a copy inside the model. Read tolerances from `spin_system.tols` (user overrides in `sys.tols`); use the existing `sys.enable`/`sys.disable` switches, pool settings, and `report` rather than adding module-specific equivalents. A cache holds recomputable data, not the only copy of an input.
- **Respect the call boundary.** For a context-based experiment, the caller supplies the system, sequence handle, parameters, and assumptions. The context constructs the generators and manages the relevant averaging; the sequence implements the pulses, evolution, and acquisition. Use the context's actual signature: commonly `sequence(spin_system,parameters,H,R,K)`, with unused slots marked `~`. Pass the main generators as matrix arguments, not fields of an invented bundle. Retain documented exceptions: imaging appends operators, some settings are themselves operators, direct-call experiments build their own generators, and numerical utilities take their operands directly. See the [development guide](interfaces/agents/spinach-skill/references/development.md#where-information-lives) for these distinctions.
- **Use the library for the physics.** Prefer the established isotope tables, unit conversions, interaction constructors, assumptions, state/operator builders, propagation, and detection to hand-built copies. For example, use `hamiltonian`, `operator`, `state`, and `step` when they express the calculation. Dispatch on the declared formalism, not on an ambiguous array shape: a square stack of Liouville states is not necessarily a Hilbert-space density matrix. Keep specialist numerical machinery inside its owning kernel; an example should not bypass the public calculation it claims to demonstrate.
- **Separate import, simulation, and presentation.** Importers read what the source actually specifies; leave a deliberate model change, such as isotope substitution, to its owning routine. Reusable sequences belong in `experiments`, contexts in `kernel/contexts`, and scans, processing, and figures in the caller. A solver is not a file-format adapter, figure exporter, or benchmark runner.

## Spinach Kernel Coding Elegance

- Write the equation in dependency order using ordinary matrices, arrays, cells, and existing Spinach structures. Name intermediates that have physical meaning or avoid substantive repeated work. Match notation between serial, parallel, and reference forms. Keep small fixed transforms explicit when clearer.
- Use strict functional programming for new routines. Avoid new classes, generic dispatch frameworks, and mutable global state. Remove dead branches, redundant conversions, aliases, compatibility wrappers, and unused settings. Do not factor out trivial or single-use helpers. Exceptions are the required local `grumble` and substantive, repeatedly evaluated numerical callbacks, objectives, or calculations. Do not force distinct physical cases through a universal helper to save a few lines.
- Compute the requested action: do not assemble a full exponential to apply it to a state, expand a sparse or factorised operator unnecessarily, or build unrequested trajectories, Hessians, or propagators. Put dimensions and adjoints with the representation that owns them; use its normal algebra rather than a second “apply” API.
- Prefer direct array algebra and established sparse constructors. Keep loops when they express spins, ranks, slices, or independent cases more clearly; preallocate, avoid repeated conversions and large vectorisation temporaries. For parallel ensembles, prepare invariant data once and send workers what their own cases need. In MEX backends, use the native storage layout; do not copy, convert, or transpose operands merely to fit a new interface. Small costs are acceptable for clearer code; measure before claiming a speed-up.
- Distinguish exact constants from tolerances and performance cutoffs. Derive bounds, scales, and convergence decisions from the algorithm or data; do not invent an epsilon, iteration cap, or regulariser. Preserve signs, units, tensor and basis order, normalisation, and the propagation convention `exp(-1i*L*t)`. Do not silently clip, symmetrise, transpose, or change thresholds to make a calculation pass.

## Interfaces and validation

- Prefer fixed signatures; avoid optional arguments, `varargin`, and `varargout` wherever a fixed signature is possible. New inputs are required: no `nargin` defaults, shape adaptation, or guesses for missing values unless explicitly requested. Do not break current documented calls incidentally. When an interface change is intentional, migrate current callers, examples, tests, and documentation together; do not retain obsolete call forms for previous Spinach releases.
- In each non-example MATLAB function file, call the local `grumble` at entry, after any authorised defaults, and define it at the end of the file. Follow `kernel` and `experiments`: concise, informative, well-formatted errors, and no comments inside the helper. No blank lines inside it. Check the caller-controlled properties the algorithm needs; do not recursively revalidate a constructed system or properties guaranteed by its producer. Examples do not need a library grumbler merely to check their own assignments.
- Keep checks on *computed* quantities next to the calculation: for example, an assembled operator's Hermiticity or leakage from a projected subspace. Reject unsupported physics explicitly; do not catch failure and silently substitute another model.

## Spinach Programming Style Guidelines

- **Files and headers.** Put each new public function in a standalone, like-named `.m` file. Begin with a purpose, syntax, inputs, and outputs in the format of nearby kernel or experiment files; document meanings, shapes, and units. Put scientific explanation in the header, not a modification log or warning list; warnings belong in the grumbler. Preserve author attribution. Give a helper a one-line description above its signature and a single blank line of separation. If there is a quote in the comments at the end of the file, retain that quote. Each `.m` file must end with exactly two blank lines.
- **Names.** Use descriptive, concise, all-lowercase, underscore-separated variable and function names of at most 20 characters. Read the header and choose names for the quantities they represent; use familiar abbreviations such as `prop_idx`. Use textbook matrix notation where appropriate (`H`, `R`, `K`, `L`, `P`, `Q`); qualify it when several operators coexist. Use single lowercase loop indices such as `n` or `k`; do not use `i` or `l` as variables, and use `1i` for the imaginary unit. Use British spelling in function names, variable names, and comments (prefer `s` to `z`), and the Oxford comma. Preserve required API names and literal option strings.
- **Paragraphs.** Give each distinct operation exactly one purpose-caption line, without a final full stop for a single sentence. Put a blank line before the caption and after the block. In non-grumbler blocks put a blank line after the opening statement and before its closing `end`. Use four spaces for indentation (no tabs). Indent matching keywords consistently; do not indent the entire main body.
- **Statements.** Never include spaces around arithmetic operators, comparisons, logical operators, or assignment: write `a=b+c*d`. End ordinary assignments with semicolons. Start a new line after a statement-ending semicolon, except for a compact one-word plotting command such as `kgrid`. This does not change matrix row separators.
- **Continuations.** Align continued arguments with the arguments above, expression terms with their counterparts, and numerical columns by decimal point. Spaces between array entries are not operator spacing. When a name changes width, move its continuations with it. Inspect every changed multiline statement in monospaced text; automatic formatting, an unchanged syntax tree, and a clean style check do not establish visual alignment.

  ```matlab
  rho=step(spin_system,L,rho,...
           time_step);

  coords=[0.0 0.0  0.0;...
          0.0 0.0 12.5];
  ```

## Spinach example coding style

- Start from a nearby example in the same scientific family; a legacy deviation is not a new convention. Normally write `function example_name()`, with no inputs or outputs. Put editable physical parameters visibly in the body. If arguments or results are genuinely needed, use a fixed documented signature. Do not add empty library-style header sections, a parser, driver framework, or command-line interface.
- Name the experiment, system, and observable in the header. For a literature example, give the source or DOI, the figure or result, and any material differences, approximations, or omissions. Include a `Calculation time:` line when known, with relevant hardware or memory qualifications; do not invent timings or authorship.
- Use only the applicable stages: **physical specification → basis and numerical choices → Spinach housekeeping → simulation → processing → presentation**. Group related assignments; choose appropriate decimal precision. Use terse captions such as `% Basis set`; reserve `%%` for genuine major demonstrations. Use inline comments sparingly for units, labels, or aligned optimal-control parameters. Load accompanying data by relative filename, not a developer path, runtime download, or installation script.
- Usually keep `create` and `basis` together under `% Spinach housekeeping`; explicitly caption any intervening spin selection. Construct states and operators once the required basis exists. Choose the formalism, relaxation, approximation, grid, and tolerances for *this* calculation. A direct Hamiltonian calculation is appropriate when it is the subject of the example; make its assumptions explicit.
- Scan with a visible axis, preallocated output, and a captioned `for` or `parfor`. Reuse the system when only experiment settings change; rebuild it when the physical inputs require it. In optimal control, show normalised initial and target states, drifts, controls, offsets or ensemble, pulse timing and powers, penalties, optimiser settings, and initial guess. Group the `control` assignments, then call `optimcon` and the existing optimiser. Show waveform rescaling and subsequent propagation or fidelity checks.
- Keep acquisition, apodisation, Fourier transformation, coherence combination, and plotting distinct. Select `real`, `imag`, or `abs`, and the transform dimensions, for physical reasons. Use `kfigure`, the Spinach spectral plotters, and the decorations in `kernel/plotting` (`kxlabel`, `kylabel`, `klegend`, `kgrid`); use ordinary MATLAB plotting for non-spectral data with Spinach decorations as appropriate. Label axes and units; state comparison and normalisation conditions. Use `disp` or `report` for numerical results. Export a file only when it is part of the demonstration; keep generic diagnostics and regression machinery out of ordinary examples. Retain comparisons and assertions when convergence or benchmarking is the point.

  A layout excerpt (experiment parameter assignments omitted):

  ```matlab
  % Spinach housekeeping
  spin_system=create(sys,inter);
  spin_system=basis(spin_system,bas);

  % Simulation
  fid=liquid(spin_system,@acquire,parameters,'nmr');

  % Apodisation
  fid=apodisation(spin_system,fid,{{'exp',6}});

  % Fourier transform
  spectrum=fftshift(fft(fid,parameters.zerofill));

  % Plotting
  kfigure();
  plot_1d(spin_system,real(spectrum),parameters);
  ```

## Documentation and agent resources

- Read the implementation before documenting a function. Explain what it does, why, its key algorithm, and its operational limits. Do not speculate or paraphrase the code line by line. Keep stable paths, signatures, references, and scientific facts. Exclude volatile or mechanical metadata from shipped changes: LOC and aggregate counts, timestamps, checkout paths, branch labels, source SHAs, and duplicate header or call-list summaries. Put review provenance in the PR discussion. Remove low-value metadata when touching an entry, without refreshing unrelated content.
- **Wiki:** Start new function pages from `wiki_template.txt` in MediaWiki syntax. Carry over the complete source documentation header, including purpose, syntax, parameters, returns, and examples, with its original line breaks and formatting. Add an accurate narrative; do not substitute it for the header.
- **Agent resources:** Suggest installing both [the skill](interfaces/agents/spinach-skill/) and [the knowledge base](interfaces/agents/spinach-knowledge/). After a code change, update both as appropriate. Organise knowledge by source path; edit the affected entries only. Do not add line-number walkthroughs, execution-stage lists, local-helper inventories, or “Code-derived implementation details” sections; delete such sections before committing. Do not create aggregate indexes, cross-file registries, or generated navigation tables. In particular, do not recreate `etc.md`, `examples.md`, `experiments.md`, `interfaces.md`, `kernel.md`, or `tests.md` as section indexes.

## Validation and delivery

- Keep each test declaration in its own source file; use `list_tests()` to discover tests, never a parallel global list. For structurally changed functions, verify that each loads and can be called directly. For every changed MATLAB file, run the required house-style checker, MATLAB `checkcode`, and the relevant scientific validation. Compact probes are not acceptance.
- On a refactor, compare the observable and meaningful intermediates with the original under the same conditions. Use an independent small reference or limiting case when changing representation; test the assumptions of any projection, not just agreement inside the projected block. Do not change a published example's model to make a new implementation pass. Preserve the example's parameters, references, conventions, ordering, and interpretation. Seek numerical agreement appropriate to the problem, not special cases for bitwise identity.
- Review the complete diff against these rules and the user's deliverables. Can a scientist see the model, the algorithm, and its numerical cost without dismantling scaffolding? Remove what does not help, and fix any scientific, efficiency, or style shortfall. Submit the requested PR, address Codex review findings, and leave merging to the user. With the result, give a candid confession of any omissions, unsupported claims, or work not completed.
