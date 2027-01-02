# Instructions for Artificial Intelligence Agents

## General Context

*Spinach* is an open-source spin dynamics simulation library implemented in *MATLAB* (assume version R2026b Update 4 or later) with small amounts of C++/CUDA MEX. It spans many areas of physics and mathematics, including linear algebra, quantum mechanics, Lie algebras and Lie groups, as well as scientific computing and numerical methods. *Spinach* supports applications such as nuclear magnetic resonance, electron spin resonance, magnetic resonance imaging, quantum optimal control theory, and other spin dynamics related domains. This repository contains the *Spinach* codebase. All contributions or AI-generated code must adhere to the established conventions of this codebase. These conventions are summarised below.

## Task Execution Policies

### Scope, Accuracy, and Communication

* **MATLAB-only development.** Spinach development must use MATLAB only. Mixed-language work is not allowed. Use MATLAB for implementation, numerical calculations, data generation, MAT-file I/O, testing, and validation. Do not use Python, SciPy, or another language for any of these steps, even in a one-off script.

* **No drive-by edits.** Make only changes necessary for the requested outcome. Do not rewrite, refactor, replace algorithms or solvers, add dependencies, or change scientific assumptions outside the requested scope. If a broader change appears necessary, demonstrate why the narrow fix fails and obtain explicit approval before proceeding. Successful validation of a replacement does not establish that it was necessary.

* **Follow Instructions and Verify Completion:** Do everything the user asks, producing every requested file, function, section, and other output exactly as specified. Do not ignore any part of the request, cut off the output, or stop early. If in doubt, ask the user for clarification. When nobody can answer, as in an unattended run, take the most conservative reading, state the assumption at the top of the report, and carry on. Before finishing, double-check the output against every user instruction and the guidelines in this file, and evaluate its correctness and academic, software-engineering, and numerical-efficiency quality.

* **No Hallucinations, no Lies, no Errors:** You must not lie and must not fabricate information, code, or documentation. All content you generate must be accurate and supported by the *Spinach* codebase, *Matlab* documentation, cited literature, or user instructions. If you are unsure about something, refer to the existing code or ask the user for clarification.

* **No uninformative output:** You must not produce useless or uninformative output. If you are unsure about something, you must read the existing *Spinach* code and find missing information to make sure that your output is useful and informative. Generic placeholder phrases must be removed from your output if they appear. Avoid cosmetic churn unless explicitly requested and clearly beneficial.

### Preservation and Scientific Correctness

* **Preserve content:** Before delivering a rewrite of code or documentation, or an update of the agent skill or knowledge base, compare the new content with the old and list everything that was dropped. Without asking, remove only what your own change makes redundant in a function you are editing: dead code, unused variables, and comments that restate code. Remove working functionality, documented behaviour, scientific explanation, and skill or knowledge-base records only when the user explicitly approves, and list each such removal in the report.

* **Preserve correct physics:** When making code changes, do not break the physics behind the code. Before making an edit or a refactor, understand the physical meaning of the code you are touching and confirm that the edit you are about to make is appropriate and correct from the physics point of view. After you change a function, call it in *Matlab* through its public entry point, with inputs of the kind a shipped example uses, and confirm that it runs and returns the expected result. A snippet that copies part of its logic, or a toy input that never reaches the changed branch, is not acceptance.

* **Code overrules documentation:** Where code and documentation disagree, and the code is physically / mathematically correct, update the documentation to match the code.

### Changes Not Worth Making

A mathematically true statement is not by itself a reason to change the code. Before correcting or hardening an existing function, and again before opening a pull request, answer three questions: which realistic calculation goes wrong without the change, by how much, and why the change cannot be smaller. Put the answers into the pull request description. If the first question has no answer, leave the code alone. A realistic calculation is a shipped example, a documented use, or a script that a competent spectroscopist would write; a case constructed for the regression test does not count. Avoid the following:

* **Contrived triggers.** Do not add code for inputs that nobody supplies: integer or single precision parameters where every caller uses doubles, empty or NaN values, coincidences to many digits, absurd magnitudes, or scaling factors that cancel.

* **Invisible improvements.** Do not chase differences at rounding level, or differences well below the linewidth, noise, powder grid error, or model error of the calculation they affect.

* **Formal purity.** Do not replace a standard approximation or a working algorithm with a stricter one when no spectrum, rate, population, geometry, or fidelity changes noticeably.

* **Superfluous guards.** Do not add a check where the calculation already stops with an error, where the user would see the mistake at once, or where the refused input is physically legitimate. A new refusal in an existing function is justified only when *Spinach* silently returns a wrong physical answer for input that a competent user would plausibly supply; it should then take a line or two in the grumbler.

* **Patches out of proportion.** A wrong sign, factor, index, unit, or transpose is always worth correcting, however rarely the line is reached. A new branch, tolerance, flag, helper, or header paragraph for a rare case is not. If the defining equation is harder to recognise after the change, find a simpler change or make none.

Ask the same questions when reviewing a pull request: recommend closing it if no realistic calculation is affected, and recommend the smaller change if there is one. A clean automated review does not answer them.

## Spinach Programming Style Guidelines

All code contributions must follow *Spinach*’s existing coding style and structure. When writing code, adhere to the following rules:

### Planning and Reuse

* **Always RTFM:** Before writing code, check Matlab manual and Spinach knowledge base to see if some or all of the required features already exist somewhere in *Matlab* or *Spinach*. If they do, call existing functions to minimise the size and complexity of your code. Make sure that the functions you are calling actually exist in *Matlab* or *Spinach*. Never call functions that do not exist without making them first.

* **No bloat, no garbage:** Your code must be minimalist. Do not write dead code, unused variables, redundant conversions, unnecessary aliases, speculative branches, unrequested options, or other redundant items, and remove those that your change makes redundant; the content preservation rule above governs any other removal. Do not create trivial or single-use helpers; the required local `grumble` and substantive repeatedly evaluated numerical callbacks, objectives, or calculations are explicit exceptions. Elegantly extend an existing function or reuse existing Spinach features instead of adding a parallel implementation. Never implement an option or structure you have not been directly asked to implement, and never add anything unnecessary. Write functions, not classes: do not add classes, objects, or object-oriented patterns; the existing classes in `kernel/overloads` are the only exceptions.

### Information ownership and call boundaries

* **Trace a shipped example before extending a module.** Follow its data from the public inputs through construction, context, experiment, and kernel. For a utility or importer, trace the actual caller instead. The [architecture map](interfaces/agents/spinach-arch/architecture.json) locates the code; the [development guide](interfaces/agents/spinach-skill/references/development.md#where-information-lives) describes ownership and its documented exceptions.

* **Give each quantity one owner.** Describe the physical system in `sys` and `inter`, the basis in `bas`, and read the constructed fields of `spin_system` thereafter. A function that builds a reusable model from the spin system, as `cce_compile` does, stores it in a subfield of its own, such as `spin_system.cce`, and returns the updated `spin_system` rather than a second structure. Pass experiment settings in `parameters`, not in a second model, options object, or copy of the system. Use `sys.tols` for tolerance overrides and the existing pool, feature-switch, and reporting mechanisms.

* **Use the context's actual sequence signature.** In the common `sequence(spin_system,parameters,H,R,K)` contract, the context constructs the generators and manages averaging; the sequence applies the pulses, evolves the state, and acquires the observable. Keep unused argument slots as `~`. Pass the generators as operands rather than packing them into a new structure. Do not impose a sequence signature on a numerical utility or an experiment documented for direct calls.

* **Use the native calculation, not a parallel implementation.** Read the declared formalism rather than guessing from an array shape: a square stack of Liouville states is not a Hilbert-space density matrix. Prefer the existing Hamiltonian, state, operator, and propagation routines. Take dimensions and adjoints from the declared formalism and use its own algebra: in Liouville space a state is a vector and an inner product is `a'*b`; do not reshape it into a matrix to take a trace or a conjugate. Prepare invariant ensemble data once and give each worker only what it needs.

* **Keep scientific examples on the public path.** The importer reads the supplied physical data; an intentional transformation such as isotope substitution belongs to the routine that owns it. Examples specify the system, vary the experiment, and show the result. Leave reusable physics in the library. Keep test fixtures, batch exports, and regression machinery out of the demonstration unless they are its subject.

* **Preserve input types.** Do not explicitly convert data to another numeric type. Operate transparently on the types supplied by the caller. Allocate working arrays and outputs with `'like'` where needed to preserve the native type and execution device.

### Interfaces and Defaults

* **Optional arguments and shapes:** Prefer fixed signatures; avoid optional arguments, `varargin`, and `varargout` wherever a fixed signature is possible. For new inputs, require all arguments: do not add `nargin` defaults, optional arguments, `varargin`, or `varargout`. Do not write array shape adaptation code. Document input and output shapes, units, and meanings in the header and validate them in the grumbler where required. Preserve existing documented call patterns when modifying a legacy function; do not introduce unsolicited API breaks.

* **Default values:** Defaults are discouraged: *Spinach* has a policy of not guessing or assuming anything unobvious. If some variable is missing from the user input, that is normally an error: do not set a default value unless specifically told to do so. *Matlab* itself catches an argument missing from the function signature; the grumbler catches a field missing from an input structure.

### Input Validation

* **Input Validation with `grumble`:** All non-example `.m` files must perform input argument validation at the start of the main function using the `grumble` helper. After the function definition and any default values that the user has asked for, call an internal helper function named `grumble` to check the validity of arguments. Define the full `grumble` helper at the end of the same file. Do not add a `grumble` to examples. Matlab's validateattributes function is not permitted in grumblers, use explicit validation (if ... error('...'); ... end) with informative error messages when validation fails.

* **Validation Helper Requirements:** Put ordinary input checks in the local `grumble`, verifying every input argument’s caller-controlled properties needed by the algorithm. Follow the exact style and messaging of existing helpers in `kernel` and `experiments`: concise, informative, well-formatted errors, and no comments inside the helper. Keep genuinely computed-domain checks beside the quantity they inspect, as in relaxation calibration. Reject unsupported cases clearly; do not catch an error and silently substitute different physics.

* **Do not validate guaranteed aspects:** Do not recursively revalidate a Spinach structure or recheck properties already guaranteed by its producer. If another Spinach function sets specific shapes and types, check only input values where appropriate. Do not over-check or introduce pointless ass-cover checking.

### File Layout, Naming, and Formatting

* **Function File Structure:** Each new function must reside in its own standalone `.m` file. Use four spaces for indentation (no tabs); the body of a function is not indented relative to its `function` line. Each `.m` file must end with exactly two line breaks after its last line of text, which an editor shows as two blank lines; `exorcise` rejects anything else. Helper functions, if any, should be separated from the preceding text by only one blank line. If there is a quote in the comments at the end of the file, retain that quote in all edits. Every `end` keyword must be correctly indented. Continuation layout follows the alignment rule below. Control-flow blocks outside grumblers follow the block layout rule below. Grumbler code needs no blank lines anywhere.

* **Continuation Alignment (not block indentation):** Four-space indentation applies to control-flow blocks; it is not a blanket rule for lines continued with `...`. Align continued arguments with the corresponding arguments or opening-delimiter contents above, align continued expression terms structurally, and align numerical array columns by their decimal points. Preserve meaningful existing continuation columns when restyling; never flatten them to a uniform four-space indent or accept an automatic formatter's output without inspection. If an earlier edit changes the width of the text providing the alignment anchor, adjust the continuation columns accordingly. Review every affected multi-line statement in monospaced text: syntax checks, unchanged syntax trees, and generic style checks do not establish visual alignment. For example:

  ```matlab
  rho=step(spin_system,L,rho,...
           time_step);

  coords=[0.0 0.0  0.0;...
          0.0 0.0 12.5];
  ```

* **Naming Conventions:** Use descriptive, concise, all-lowercase, underscore-separated variable and function names of at most 20 characters. Read the current function documentation and consider each variable’s context, content, and role before naming it; avoid ambiguous or vague names. Use standard, commonly understood or documented abbreviations, such as `prop_idx` for a property index. Follow nearby naming patterns when in doubt. Uppercase textbook operator names (`H`, `R`, `K`, `P`, `Q`) and matrix names matching their mathematical notation are permitted. Loop counters should be single lowercase letters, such as `n` and `k`; do not use `i` or `l` as variables, and use `1i` for the imaginary unit. Use British spelling in function names, variable names, and comments, preferring `s` to `z` where both are allowed, and use the Oxford comma. Preserve required API field names, literal option strings, and existing API spellings rather than renaming them to satisfy these conventions.

* **Operator Spacing:** Never include spaces around arithmetic operators (`+`, `-`, `*`, etc.), logical operators (`==`, `>`, `<=`, etc.), or the assignment operator (`=`). Write expressions like `a=b+c*d` without spaces. Spaces used to separate or align entries in numerical arrays are not operator spacing.

* **General Formatting:** The rules in this file take precedence over existing code. Where this file is silent, mimic the existing code: refer to functions in the `kernel` and `experiments` folders for style and structure. Where existing code departs from a rule in this file, it is a legacy deviation, not an example to follow.

* **Paragraph spacing:** Each logically distinct code stage must be preceded and followed by a blank line and must have a comment line as its first line. Blank lines inside control-flow blocks follow the block layout rule below.

* **Control-flow block layout (compact or padded, never mixed):** The rule covers `if`, `for`, `while`, `switch`, `parfor`, `spmd`, and `try` blocks outside grumblers, together with their `elseif`, `else`, `case`, `otherwise`, and `catch` lines. Every block takes exactly one of two layouts:

  - *Compact:* keyword lines and statements on consecutive lines, with no blank line and no comment anywhere inside the block, directives such as `%#ok` excepted, and at most three statements in each branch; a nested block counts as one statement, and statements that share a line count separately. The caption above the block describes all of it.

  - *Padded:* one blank line after every keyword line and one blank line before every following keyword line, the closing `end` included; every branch body opens with its own caption comment. Split a long branch body into short captioned stages.

  A short single-statement conditional may sit on one line, as in `if exitflag, break; end`. `exorcise` in `kernel/integrity` tests this rule. For example:

  ```matlab
  % Catch a non-finite objective
  if ~isfinite(fx)
      error('the objective is not finite.');
  end

  % Get the search direction
  if n==1

      % Take a conservative step at the first iteration
      dir=g.*(~frozen);
      dir=0.01*dir/max(abs(dir));

  else

      % Update the history and ask LBFGS
      dx_hist=[x(~frozen)-old_x dx_hist];
      dg_hist=[g(~frozen)-old_g dg_hist];
      dir(~frozen)=lbfgs(dx_hist,dg_hist,g(~frozen));

  end
  ```

* **Semicolon ends the line:** When writing new code outside examples, a new line after a semicolon is mandatory. One exception is the one-line conditional of the block layout rule above. Another is data plotting blocks, where one-word commands like `kgrid` may be placed after a semicolon that terminates the preceding command to get more compact and visually elegant code.

### Comments and Function Headers

* **Code Comments:** Above every conceptually distinct operation, write exactly one line explaining its purpose, preceded by one blank line. Omit the final full stop for a one-sentence comment. Put extended explanations in the function header rather than long body comment blocks.

* **Function Documentation Header:** Every function file must begin with a documentation comment block that describes the function’s purpose and, where applicable, its usage syntax, input parameters, and outputs. For non-example functions, format this documentation header exactly as seen in the `kernel` and `experiments` directories, and do not omit any expected sections. For examples, follow the Spinach example coding style below; no-argument, no-output demonstrations must not acquire empty library-style `Inputs`, `Outputs`, or `Syntax` sections. Helper functions should have a one-line comment above their signature with a description of what they do. Preserve existing author attribution.

* **Library function headers:** Start with a short statement of purpose and the calling syntax. Follow `Syntax:` immediately with `Parameters:` for inputs, then `Outputs:` for return values. Omit sections that do not apply. List arguments in signature order. Give each argument and each caller-supplied structure field its own entry, using the full field name (e.g. `parameters.spectrum.window`). Put its meaning, shape, units, allowed values, and any existing default in that entry, not in a prose block before or after the list. Use the same format for outputs.

* **Entry layout:** Align the hyphens between names and descriptions within each section. Align continuation lines under the description and separate entries with a blank comment line (`%`). Put short algorithm notes and caveats after the outputs, without repeating the argument descriptions. See [cce_spectrum.m](kernel/cce/cce_spectrum.m).

* **Function header compactness:** Do not turn function headers into modification logs and warning lists. A condition that can be tested from the inputs belongs in the grumbler; a caveat that cannot be tested stays in the header as a short `Note:`, as in existing headers.

### Code restyling rules

- In large homogeneous assignment blocks, do not move numbers that are decimal-aligned between adjacent lines: that is done for readability.

- Do not restyle short instruction sequences like "command; command; command;" when they are on the same line: that is done for readability.

- Before addressing a code style violation, consider if the violation may be intentional to improve code readability. Do not restyle violations that are clearly intended to improve code readability.

## Spinach Kernel Coding Elegance

Keep the scientific model, algorithm, and numerical costs directly readable. Apply these rules alongside the programming style above; retain established API behaviour. Read this section before writing or refactoring a Spinach function, and apply the final review before delivery. If the functionality being requested already exists in Spinach in some form, draw the user's attention to that before proceeding; in an unattended run, use the existing functionality and say so in the report.

### Write the calculation, not a framework

- **Start from a nearby kernel analogue.** Read its scientific contract and implementation before designing the change; apply the existing-capability and minimalism rules above.

- **Keep the mathematics visible.** Use expressions that a domain scientist can match to the defining equation. Keep small fixed transforms explicit when that is clearer than a generic implementation. Introduce an intermediate when it names a physical quantity, exposes a numerical stage, or avoids meaningful repeated work—not merely to rename an expression.

- **Use direct data flow.** Arrange the body in dependency order, with one conceptually distinct operation per captioned block. Prefer ordinary matrices, arrays, cells, and existing Spinach structures. Do not introduce a class, dispatcher framework, configuration parser, or mutable cache for a routine calculation.

- **Abstract scientific reuse, not typing effort.** Do not force distinct physical cases through a more complicated universal mechanism merely to eliminate repeated lines. When cases share their numerical core, such as the same solver or propagation, feed that core from a short case-specific paragraph in the existing function; write a separate path only where the mathematics itself differs.

- **Do not make ugly penny-pinching edits.** It is acceptable to incur small additional computational costs if that produces more elegant and compact code.

- **No bit-wise identity requirement.** For code re-factors, good numerical agreement is sufficient, bit-wise identity is unnecessary: do not introduce ugly clauses to preserve exact previous numerical output. Keep the call syntax and documented behaviour unless the user asks for a break.

### Make the numerical representation earn its cost

- **Compute only what the caller needs.** If an operator action suffices, do not materialise the full operator or exponential. Do not allocate a trajectory, Hessian, or accumulated propagator unless requested. Preserve sparse, factorised, or matrix-free structure until an operation genuinely requires expansion.

- **Use MATLAB operations where they express the mathematics clearly.** Prefer direct array algebra and established sparse constructors to hand-built book-keeping. Keep loops when they naturally traverse spins, tensor ranks, pulse slices, or independent cases. Do not replace a readable loop with dense broadcasting, elaborate indexing, or a large temporary merely to call the result vectorised. Preallocate growing results and avoid repeating expensive conversions inside loops.

- **Give numerical decisions a reason.** Derive scales, convergence decisions, and bounds from the algorithm and data where possible; reuse the relevant Spinach tolerance policy. Distinguish exact mathematical constants from numerical tolerances and performance cutoffs. Do not introduce an unexplained epsilon, iteration cap, size threshold, or regulariser. Do not silently change established thresholds during restyling, and do not claim a performance improvement without measurement.

- **Preserve the scientific contract.** Keep units, signs, normalisation, basis order, shapes, and operator conventions explicit. For propagation, retain the convention `exp(-1i*L*t)`. Do not silently symmetrise, renormalise, clip, transpose, or regularise an input to make the calculation work; such operations need a documented mathematical role and compatibility with the requested behaviour.

## Spinach example coding style

### General character

Spinach examples are compact, readable scientific demonstrations, not applications or general-purpose APIs. The reader should be able to follow the physical model, numerical choices, calculation, and result from top to bottom. Parameters are visible assignments; the calculation uses existing Spinach functions; plotting or a short numerical report completes the demonstration.

The common shape is **physical specification → basis and numerical options → Spinach housekeeping → experiment or calculation → processing → presentation**. This is a dependency order, not a compulsory list of sections: a tensor visualisation or numerical benchmark should not acquire an irrelevant spin-system setup.

### Instructions for future examples

#### 1. Make the example a direct demonstration

- Put the main example in a standalone `.m` function file whose name describes the experiment, system, or feature. Match the function name to the filename.

- Normally use `function example_name()` with no inputs or outputs. Put the chosen physical parameters directly in the body, where the reader can edit them. These are the specification of the example, not fallback values for missing arguments.

- If the demonstration genuinely needs inputs or returns results, use a fixed signature and document every argument, shape, and unit, following the interface rules above.

- Keep the scientific calculation in sight. Do not turn a short example into a driver framework, configuration parser, class, command-line interface, or collection of tiny helpers.

- Put reusable pulse-sequence or general library functionality in its appropriate library location rather than burying a new implementation in an example.

#### 2. Start with a scientific header

- Before the function signature, describe the physical problem and what the example calculates or demonstrates. Name the experiment, molecule, material, algorithm, or observable precisely.

- For a literature-based example, give the relevant DOI or source and identify the figure or result being demonstrated. State material differences, approximations, and omissions without implying an exact reproduction when it is not one.

- Keep an ordinary header short. Use additional paragraphs when scientific interpretation requires them; do not move that discussion into long comment blocks in the executable body.

- Include a `Calculation time:` line when known, with hardware or memory qualifications when important. Do not invent a timing or copy another example's timing without evidence.

- Retain author attribution, normally the authors' email addresses or names, at the end of the header. Do not invent authorship.

#### 3. Organise the body into small, captioned blocks

- Follow the one-line body-comment rule above, using short purpose captions such as `% Basis set`, `% Simulation`, or `% Fourier transform`.

- Group related assignments together: magnetic field and isotope specification; Zeeman and coupling data; coordinates; relaxation; basis; algorithmic options; experiment parameters. Use only the groups the demonstration needs.

- Keep physical and numerical choices explicit. Preserve tensor component order, spin order, units, phase conventions, and normalisation. Comments should explain non-obvious choices, not merely translate assignment syntax into English.

- Use inline comments sparingly for units, parameter roles, or labels within data arrays. Aligned inline captions are particularly characteristic of optimal-control parameter blocks.

- Use `%%` only when a long example genuinely has separate major demonstrations. Ordinary operation blocks use `%`, without banners or numbered workflow narration.

- Use the appropriate number of decimal places for each physical parameter.

#### 4. Use the familiar Spinach data flow

- Keep the conventional structure names: `sys`, `inter`, `bas`, `spin_system`, `parameters`, and, for optimal control, `control`.

- Specify system and interaction data directly or obtain them from an existing Spinach importer or standard-system function. Use accompanying example data by relative filename; do not bake in a developer's absolute paths or introduce runtime downloads and installation machinery.

- Set the formalism, approximation, relaxation model, grids, and important tolerances deliberately. Do not copy another system's numerical choices without understanding them.

- Normally keep `create()` followed by `basis()` together under `% Spinach housekeeping`. Where necessary, perform spin selection or other system changes between them, and caption those operations explicitly.

- Construct states and operators after the required basis is available. Make assumptions explicit where the example constructs Hamiltonians directly.

- For standard experiments, call the appropriate context with an existing sequence handle, such as `liquid(spin_system,@acquire,parameters,'nmr')`. Direct Hamiltonian construction and propagation are appropriate when those operations are themselves the demonstration.

- Keep acquisition, apodisation, Fourier transformation, coherence combination, and plotting distinct. Use the signal component and transform dimensions appropriate to the experiment; never make `real`, `imag`, or `abs` an interchangeable cosmetic choice.

This familiar passage from an acquisition example illustrates the block rhythm:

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
kfigure(); plot_1d(spin_system,real(spectrum),parameters);
```

The intervening experiment-parameter block is omitted here; this is a layout excerpt, not a complete example.

#### 5. Keep sweeps and optimal control readable

- Use a straightforward `for` or `parfor` when scanning one physical parameter. Define the scan axis visibly, preallocate results, and caption the work inside the loop.

- Reuse the spin system when only experiment parameters change; rebuild it when the scanned system or interaction data require that. Do not hide this distinction behind a generic runner.

- For optimal control, show the initial and target states, their normalisation, drift and control operators, offsets or ensemble, pulse timing and powers, penalties, optimiser settings, and initial guess in a logical order.

- Keep `control` assignments in one readable block, then call `optimcon()` and the appropriate existing optimiser. Make waveform rescaling and any subsequent propagation or fidelity calculation explicit.

#### 6. Match the typography and naming

- Apply the programming style above, with no extra indentation for the entire main function body.

- End ordinary assignments with semicolons. In examples, short, closely related operations may share a line; do not compress a scientific stage into a dense chain of unrelated statements.

- Wrap long calls and expressions with `...`. Align tensor and coordinate rows where that improves readability.

#### 7. End with the scientific result

- Instead of Matlab plot decoration functions (xlabel, title, legend, etc.) use Spinach plot decoration commands from `kernel/plotting` directory.

- Prefer Spinach's plotting conventions: `kfigure`, `plot_1d` or `plot_2d` for spectra, and `kxlabel`, `kylabel`, `klegend`, and `kgrid` where appropriate. Use standard MATLAB plotting when the result is not a standard spectrum.

- Give axes physical labels and units. Make normalisation and comparison conditions explicit; do not silently rescale away a physical difference.

- Use a concise `disp` or `report` for quantities that are better reported numerically. Save a figure, waveform, or data file when it is part of the demonstrated workflow, not as automatic reporting boilerplate.

- Keep assertions and reference comparisons when correctness, convergence, or benchmarking is the subject of the example. Do not graft a generic test harness or progress-reporting framework onto an ordinary simulation.

### Applying the instructions

Choose a nearby example from the same scientific family as the starting point, then apply the rules above. Preserve the existing scientific content when restyling: parameter values, data, references, approximations, ordering, and result interpretation must not change accidentally. Follow the current repository's `AGENTS.md` if its rules change. Legacy deviations are not instructions for new code.

## Documentation and Agent Resources

### Shared Documentation Rules

* **Accurate Description:** Before writing a Wiki narrative, agent skill entry, or knowledge-base entry for a Spinach function, thoroughly analyse its implementation and understand what it does, how it works, and its key algorithms. Only then write a brief but informative explanation of the function’s behaviour and important operational details. Keep Wiki narratives factual and clear; never speculate or introduce information not present in the code.

* **No inconsequential PR or documentation entries:** Do not add mechanically derived or transient metadata to pull-request changes, the shipped knowledge base, the agent skill, or Wiki documentation when it adds no useful explanation and creates avoidable merge conflicts. This includes LOC and source-line counts, indexed-file and aggregate-line counts, generation timestamps, source commit IDs, transient branch/snapshot labels, checkout-specific absolute paths, and, in the knowledge base and the skill, duplicate source-header or call-list restatements; a Wiki page carries the header over as required below. Keep stable file paths, signatures, scientific and numerical facts, meaningful references, and substantive descriptions. Commit IDs needed for review or provenance belong in PR discussion or job records, not in shipped documentation. When updating an entry, remove existing low-value metadata without refreshing unrelated content.

### Wiki Instructions

*Spinach* maintains a Wiki for function documentation. When asked (or required) to create or update a function’s Wiki page, apply the shared rules above and the following requirements:

* **Use the Template:** Always use the provided `kernel/conventions/policies/wiki_template.txt` file (with MediaWiki syntax) as the starting point for any new function’s Wiki page. This template defines the required sections and formatting.

* **Complete Information:** The Wiki entry must include all relevant documentation from the function’s source file. This means every detail from the function’s top comment block (purpose, arguments, returns, usage examples, etc.) must appear on the Wiki page. Do not omit or summarise crucial information – carry it over exactly as in the code.

* **Preserve Formatting:** Keep the line breaks and general formatting of the original function’s documentation header intact in the Wiki page. This ensures consistency between the code and its documentation. For example, if the code’s documentation has separate lines for each parameter, the Wiki should reflect the same line structure.

### Agentic Skill and Knowledge Base

*Spinach* maintains an AI agent skill in `interfaces/agents/spinach-skill` and an AI agent knowledge base in `interfaces/agents/spinach-knowledge`, both to enable third-party AI agents to use Spinach competently. After each Spinach code change, update both appropriately, applying the shared preservation and description rules above. The following additional rules apply to the knowledge base:

* **No line-by-line code regurgitation:** A knowledge entry explains what a function or example does and why; it never restates the source one line at a time. Bullets of the form "Lines 40-41: magnet field; implemented by `sys.magnet=6.9156`" or "Line 18: computes `root_dir` using `root_dir=fileparts(...)`", and sections that list execution stages, control flow, state assignments, or local helper signatures with line numbers, carry no information beyond the source file and are prohibited. Do not add a "Code-derived implementation details" section or any of its subsections to an entry; mechanically generated text of that kind must be deleted before the entry is committed.

* **Local knowledge edits only:** Organise the knowledge base by source-file path: a change to one source file updates its corresponding knowledge entry, if the change warrants documentation, and any other entry whose substantive description is actually affected. Do not ship aggregate category or repository indexes, cross-file registries, generated navigation tables, or other knowledge files that must be refreshed when unrelated source files change. Use the directory layout and file search to discover entries. Keep each test declaration in its own source file. Never maintain a global test list; use `list_tests()` to inspect the discovered suite. Never recreate the removed section-wide indexes (`etc.md`, `examples.md`, `experiments.md`, `interfaces.md`, `kernel.md`, `tests.md`).

## Delivery

### Review before delivery

- **Review for subtraction before delivery.** Apply the minimalism rules above while keeping the scientific calculation locally understandable; compactness is not code golf. Compare against the original to preserve scientific content and established behaviour. Run MATLAB `checkcode` and the applicable validation on every changed MATLAB file. Also run `exorcise('offline',file_name)` on each changed MATLAB file outside `examples/` and `tests/`. Both trees are out of scope for `exorcise`, including single-file checks; the house style still applies to both. Style compliance does not prove numerical correctness.

- **Run the tests that matter.** Run the registered tests that exercise the code you changed, with `run_tests('pattern',...)`, and report which ran and how many passed. Add a regression test when you fix a bug or add functionality that no registered test reaches. Do not write tests for example files under `examples/`. Run the full suite only when the user asks.

- **Final review question:** Can a Spinach scientist see the model, the algorithm, and the numerical costs directly, without mentally dismantling software scaffolding? If not, simplify the design before polishing its formatting.

* **Pull request merging requires permission:** When asked to submit a pull request, prepare it and address Codex bot review comments, but do not merge the pull request. Merging is something the user will do after reviewing the pull request.

## Confession After Work is Done

End the final report with a confession: list everything you skipped, left unverified, or did not complete. If there is nothing, say so in one line.

