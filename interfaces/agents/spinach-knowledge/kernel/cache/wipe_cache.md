# kernel/cache/wipe_cache.m

- Signatures: `wipe_cache()`, `wipe_cache(spin_system)`
- Implementation: <https://github.com/IlyaKuprov/Spinach/blob/main/kernel/cache/wipe_cache.m>

## Contract

Requests cache cleanup using the scratch-folder settings in a Spinach system object. Without an argument it uses the installation's scratch directory without initialising a simulation or replacing an existing process pool. It returns immediately if that directory is absent. It then checks that `spin_system.sys.scratch` is present and names an existing directory, reports the request, sets `spin_system.tols.cache_mem = 0`, and calls `cacheman(spin_system)`. The function has no explicit return value.

## What the cleanup call does

The called cache manager computes its age cutoff as `now - spin_system.tols.cache_mem`; with the zero value set here, the cutoff is the current time. It examines entries matching `spinach_*` in `spin_system.sys.scratch` and removes entries whose modification date is strictly earlier than that cutoff. Keep results outside top-level `spinach_*` entries. Only an exact directory path match to the current pool's `JobStorageLocation` is exempt. Other eligible directories are removed recursively, including files with unrelated names; individual removal failures are caught quietly. The manager first tests that it can write a temporary MAT-file in the scratch directory and errors if that test fails. It reports positive deletion counts only when reporting is enabled; the no-argument call suppresses these messages.

Accordingly, `wipe_cache` requests zero-age cleanup through `cacheman`; it does not itself issue a blanket deletion of the scratch directory. The entries considered and the results are those of the cache manager's `spinach_*` scan.

## Input

- `spin_system` — Spinach object whose `sys.scratch` field identifies an existing scratch directory.

## Reference

- [Spinach Wiki: `wipe_cache.m`](https://spindynamics.org/wiki/index.php?title=wipe_cache.m)
