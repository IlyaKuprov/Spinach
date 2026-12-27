# examples/quantum_tech/circuit_qed/cavity_safe_dephasing.m

The SAFE example compares Ramsey coherence between dressed cavity states connected to |g,0⟩ and |g,1⟩ with the transmon drive off and at the numerical sweet spot. The latter is a zero of the transition’s first-order flux sensitivity, not a zero of the dissipative decay rate.

For the undriven pair the transmon occupation vanishes, leaving angular sensitivity D = dwb_dphi × sens_c. With the two-sided flux spectrum S(f) = A²/|f| used by pink_noise, both frequency signs contribute to the slow phase variance. Gaussian coherence is exp(−Var(phase)/2), so the leading term in the negative log of the coherence is (ADt)² ln[1/(2π f_ir t)] for 2π f_ir t ≪ 1. The analytical reference evaluates this logarithm at the simulated undriven T₂; it is not an exact finite-band prediction.
