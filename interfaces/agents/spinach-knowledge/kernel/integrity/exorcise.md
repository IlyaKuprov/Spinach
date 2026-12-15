# kernel/integrity/exorcise.m

Source: [MATLAB implementation](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/integrity/exorcise.m) · [Spin Dynamics Wiki](https://spindynamics.org/wiki/index.php?title=exorcise.m).

- Signature: `exorcise(mode,file_name)`

## Purpose

Scans MATLAB files in the Spinach distribution for source-convention violations. It is a source-integrity check, not a numerical, chemical-flow, or line-shape routine.

## Scan and checks

The source recursively enumerates `.m` files under `kernel`, `interfaces`, `experiments`, and `etc`, excludes the listed foreign package directory `jsonlab-1.5`, and randomises the file order. It checks formatting (including consecutive blank lines, tabs, and the required file ending), function structure and the `grumble` consistency check, the length and sections of the introductory documentation, a Wiki link, portable `filesep` path construction, explicit norm types, an `otherwise` branch in each `switch`, and the layout of control-flow blocks outside `grumble`: each block is either compact (no blank line or comment inside, trailing comments included and directives such as `%#ok` or `#NORMOK` excepted; at most three statements in a branch, a nested block counting as one, statements that share a line counting separately, and an array written over several rows counting as one statement) or padded (a blank line after every keyword line and before every following one, each branch body opening with a comment). It also flags `disp` use when `spin_system` is available. Source markers `#NGRUM`, `#NHEAD`, `#NWIKI`, and `#NORMOK` mark the corresponding documented exceptions.

For source violations, the first failing file encountered is opened with MATLAB `edit` and the routine raises an error; because the scan order is randomised, this is not an exhaustive report of every failing file. The online mode additionally checks whether the URL in a file's header can be reached as a documentation page; offline mode skips that Wiki check. The online request uses MATLAB's native `webread` API with text content, the `spinach_exorcism_module` user agent, and no connection timeout. HTTP and connection errors retain the missing-documentation diagnostic, and successful requests retain the quarter-second pause.

## Input and output

`mode` must be a character string equal to `'online'` or `'offline'`; other values fail in `grumble(mode,file_name)`. The optional `file_name` is a character string with the path to an existing `.m` file; when it is given, only that file is inspected, with the same checks and the same folder-based exemptions, and when it is omitted the whole distribution is scanned. The routine returns no value. It does not compute a physical quantity, so no equation, normalisation, output shape, or frequency units apply.

## Source guard

The mode/type validation is the public-input guard. Source-level gates are enforced as encountered and halt at the first detected violation after opening the file in the editor.

Related checks: [`existentials.m`](./existentials.md) checks startup prerequisites and path visibility; [`patrol.m`](./patrol.md) checks and executes selected examples.

The repository excludes `examples/` and `tests/` from this audit. An explicit path bypasses directory selection, so do not pass files from either tree to `exorcise`. Both trees remain subject to the house style and MATLAB `checkcode`.
