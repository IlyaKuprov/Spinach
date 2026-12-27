# tests/kernel/test_prop_cache.m

[Source](https://github.com/IlyaKuprov/Spinach/blob/main/tests/kernel/test_prop_cache.m)

`result=test_prop_cache()` checks shared-cache agreement with fresh propagation after changing cleanup, storage thresholds, and backend policy, including both policy insertion orders and worker retrieval. It uses the standard regression result helpers and a private one-worker Spinach process pool. Run in a fresh MATLAB session: the test clears and counts the entire ValueStore, so it rejects an existing pool before calling `create` and closes its own pool on return or error. The backend partition check uses a small unscaled generator and does not require or validate GPU hardware.
