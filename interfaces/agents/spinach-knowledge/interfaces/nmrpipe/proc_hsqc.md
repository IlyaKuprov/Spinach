# interfaces/nmrpipe/proc_hsqc.com

Run `proc_hsqc.com file_root output.ft2` in a tcsh environment with NMRPipe
available via `NMRBIN` or the search path. The script combines the positive
and conjugated negative F2 spectra from `file_root_pos.fid` and
`file_root_neg.fid` before transforming the States data along F1.

The input directory must be writable: each run uses `mktemp -d` there for
its own intermediates and removes them on success or a checked processing
failure. Use distinct output names for concurrent runs on the same FIDs;
NMRPipe overwrites the requested spectrum.
