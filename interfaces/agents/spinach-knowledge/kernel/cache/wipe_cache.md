# kernel/cache/wipe_cache.m

- Signatures: `wipe_cache()`, `wipe_cache(spin_system)`
- Implementation: <https://github.com/IlyaKuprov/Spinach/blob/main/kernel/cache/wipe_cache.m>

## Contract

With an argument, `wipe_cache(spin_system)` uses the existing directory in `spin_system.sys.scratch`. Without one, it reads `sys.scratch` from `autoexec.m`, falling back to the installation's scratch folder. The no-argument call silently skips a missing folder and does not initialise a simulation, replace the current process pool, or clear its ValueStore. Both forms request zero-day retention from `cacheman` and return no value.

## What the cleanup call does

The called cache manager computes its age cutoff as `now - spin_system.tols.cache_mem`; with the zero value set here, the cutoff is the current time. It examines entries matching `spinach_*` in `spin_system.sys.scratch` and removes entries whose modification date is strictly earlier than that cutoff. Keep results outside top-level `spinach_*` entries. Only an exact directory path match to the current pool's `JobStorageLocation` is exempt. Other eligible directories are removed recursively, including files with unrelated names; individual removal failures are caught quietly. The manager first tests that it can write a temporary MAT-file in the scratch directory and errors if that test fails. It reports positive deletion counts only when reporting is enabled; the no-argument call suppresses these messages.

Accordingly, `wipe_cache` requests zero-age cleanup through `cacheman`; it does not itself issue a blanket deletion of the scratch directory. The entries considered and the results are those of the cache manager's `spinach_*` scan.

## Input

- `spin_system` — Spinach object whose `sys.scratch` field identifies an existing scratch directory.

## Reference

- [Spinach Wiki: `wipe_cache.m`](https://spindynamics.org/wiki/index.php?title=wipe_cache.m)
