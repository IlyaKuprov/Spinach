# HADES one-spin fixture

Prepares normalised Sz and Sx states and a single Sy control for a one-second Hilbert-space rotation. The returned control specification has not yet passed through optimcon, so tests can vary its ensemble, pulse, and optimiser settings. Two-output calls never open or replace a pool. Tests of worker ownership or empty reductions request the third output: when no pool exists, it holds a cleanup guard for a two-worker pool started through Spinach's public setup. A pre-existing pool is always borrowed as-is, even if it has only one worker.
