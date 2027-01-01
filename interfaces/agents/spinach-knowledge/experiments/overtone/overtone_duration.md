# experiments/overtone/overtone_duration.m

Use `duration=overtone_duration(spin_system,parameters,target)` to choose a pulse length in seconds before an average-mode overtone experiment. Specify `parameters.spins` and the offset `parameters.rf_frq` in Hz first. Recalculate the duration if the offset changes.

The signed overtone frequency is −2γB₀/(2π) in Hz. Subtract the offset and take the magnitude to get the cosine carrier frequency f. The nearest stroboscopic endpoint is `round(target*f)/f`; a zero carrier or a count rounding to zero is rejected. The second output is the positive angular frequency in rad/s.

The experiment checks the submitted duration rather than silently rounding it. For a prescribed fractional pulse length in CP or pulse–acquire, use `method='fplanck'` instead.
