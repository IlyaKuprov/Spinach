# Checkpoint restart and size validation

A private temporary scratch directory isolates the waveform checkpoint. The second, zero-iteration run has a different guess but must restore both the previously optimised coordinate and the frozen value, with reset counters. A checkpoint of the wrong size must produce a size diagnostic.
