# test_hades_groups

The fixture checks complete, balanced ownership and the analytical transfer for a single default group with one, two, and five cases. A six-row budget thins eight correlated drift/power pairs. The checks derive the expected mass, parity group, and fixed-check selector from the retained catalogue, not from an assumed row order. Within each group, worker counts differ by at most one; its overlap must equal the weighted sum of rotations through the case-specific drift plus RF angle. If no pool already exists the test starts and releases its own two-worker Spinach pool; on an existing single-worker pool it reports the topology limit rather than replacing the pool. On a pool with at least two workers, two ordered groups of one case per worker distinguish stratification from contiguous drift blocks. Twelve singleton groups must share the full-monitor load to within one case and reproduce the exact mean rotation.

Run with `run_test('optimcon/hades_groups')`.
