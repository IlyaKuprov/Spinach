# kernel/states/coil_state.m

`rho=coil_state(spin_system,states,spins)` constructs an unweighted observable as a Hilbert operator or Liouville detection vector. It preserves the state-description API: isotope and numeric spin sums, local product specifications, level projectors, and unweighted per-substance wavefunctions. All three arguments are required; wavefunctions use an empty spin list. There is no method selector.

In spherical-tensor Liouville space, exact construction multiplies tensor-descriptor coefficients by the single-spin left-product table entries acting on the unit coordinate, then projects them directly into the hosting basis. It does not allocate full superoperators. Identity terms retain their hosting substance, including in level-projector expansions. Sums contribute once per selected spin; local identity products contribute once. Product specifications crossing substances are rejected by `which_subst`.

Concentrations never enter this constructor. Zero population does not suppress detection terms retained by the basis. Use `state` for a preparation `c*X/d` in a block of concentration `c` and Hilbert dimension `d`. A rank-`r` projector on `m` active levels requires the factor `m/r` for full preparation, not detection. Zeeman Liouville construction uses a direct sum of vectorised local identities; Hilbert construction returns the block-local operator.

In wavefunction formalism, `states` must give one numeric projection per spin, not operator labels. This unweighted primitive stacks one product ket per substance, including the scalar ket for a spin-free block. This is storage only: no concentration weighting or incoherent mixing is represented. The concentration-weighted `state` wrapper rejects segmented wavefunction requests.

Direct spherical-tensor projection hashes full query descriptor rows and matches them to cached `bas.row_hash{n}` using `hash_ismember`; reference basis rows are not rehashed.

The single-spin left-product tables store nonzero `[n m k value]` records. `basis` extracts `[index 1 index value]` into `bas.unit_norm{mult}` once; detection-state normalisation uses a direct vector lookup without scanning product records.
