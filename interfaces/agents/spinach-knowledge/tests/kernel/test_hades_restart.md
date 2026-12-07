# Checkpoint restart and size validation

A private temporary scratch directory isolates the waveform checkpoint. The second, zero-iteration run has a different guess but must restore both the previously optimised coordinate and the frozen value, with reset counters. A positive-budget restart must evaluate the saved waveform first, advance its free coordinate, retain its frozen coordinate on every evaluation, and count only calls from the new search. A checkpoint of the wrong size must produce a size diagnostic.
