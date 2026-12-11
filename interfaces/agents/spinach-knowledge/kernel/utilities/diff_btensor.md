# Diffusion weighting of a gradient waveform

Use `diff_btensor` to compare the diffusion encoding of prescribed gradient waveforms without simulating a spin system. Specify the observed isotope, interval durations in seconds (one column), and the initial and final effective XYZ gradient in T/m for each interval (three columns). Equal endpoints describe a rectangular segment; adjoining intervals need not meet, so an ideal sign reversal does not need an artificial ramp.

Integrate from excitation to the time of interest. Include delays as zero-gradient intervals: previously accumulated dephasing still contributes to the b-tensor during a delay. Represent a refocusing pulse by splitting the waveform and supplying the appropriate signs on the two sides. Neither RF times nor coherence pathways are inferred.

The tensor retains the cross-axis terms in s/m². Its trace divided by one million is the scalar b-value in s/mm². The signed residual dephasing in rad/m distinguishes a balanced echo from an open trajectory. This describes encoding, not the response of restricted or exchanging spins.
