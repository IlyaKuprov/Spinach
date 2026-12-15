# House-style checker block layout rule

`test_exorcise_block_layout()` returns a standard regression result. It writes small function files into a temporary directory and inspects each with `exorcise('offline',file_name)`, so it also covers a successful single-file inspection.

A compact block, a padded block with a caption in every branch, a compact block with a `%#ok` directive after a statement, and a compact block whose single statement is an array written over several rows without an ellipsis must pass. A block that mixes the two layouts, a compact branch with more than three statements on separate lines or packed onto shared lines, a blank line, a comment line or a trailing comment inside a compact block, and a padded branch without a caption must each be rejected with the matching complaint. An uncaptioned padded block inside a grumbler must pass, because the rule does not apply there.

The fixtures carry the `#NHEAD` and `#NWIKI` exception tags, so the header and Wiki checks do not interfere. The editor call that `exorcise` makes before each complaint is shadowed by a silent stand-in in the temporary directory; the path is restored and the directory removed on exit.

Run `run_test('kernel/exorcise_block_layout')` from the main suite.
