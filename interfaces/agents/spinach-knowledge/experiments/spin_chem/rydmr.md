# experiments/spin_chem/rydmr.m

Source: [experiments/spin_chem/rydmr.m](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/spin_chem/rydmr.m)
Wiki: [rydmr.m](https://spindynamics.org/wiki/index.php?title=rydmr.m)

Signature: `A=rydmr(spin_system,parameters,H,R,K)`

This is a singlet-singlet radical-pair recombination calculation using the full chemical-kinetics superoperator. The inputs `H`, `R`, and `K` are same-sized numeric matrices: respectively the Hamiltonian commutation superoperator at the field of interest (including any applicable Zeeman terms), the relaxation superoperator, and the chemical-kinetics superoperator. The source composes `L=H+1i*R+1i*K`.

The fractional yield conditions on one pair in the unique named singlet-selector reactant, even for an initially empty pool. The two-electron singlet uses the record's electron indices and is normalised to unit 2-norm. BiCG solves `L*x=S` with at most `numel(S)` iterations. A nonzero solver flag raises `Spinach:rydmr:solverFailure` with the flag and relative residual. Only a converged solution gives a scalar fractional singlet yield `A=reaction.rate*imag(S'*x)`.

The required `parameters` field is `tol`, a positive real scalar BICG tolerance. The source comment says `1e-2` is generally a good tolerance; this is guidance in the source, not a result measured for a particular system. The chemistry must contain exactly one named `singlet` or `jones-hore-singlet` selector record with a numeric rate; ambiguous or missing channels are rejected.

Every reaction must have empty products. Tracked stationary product populations make the full-space source resolvent inconsistent; they are rejected with `Spinach:rydmr:trackedProducts`. Use time-domain propagation, for example `cidnp_transport`, when products are tracked. Without spin mixing, the yield is unity if the singlet sink has a positive rate and is the only process draining the prepared singlet.
