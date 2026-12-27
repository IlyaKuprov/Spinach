# examples/dnp_liq/ccdnp/analytical_en.nb

This Wolfram notebook derives relaxation rates for one electron and one
nucleus. The fluctuating Hamiltonian enters a double commutator with its
interaction-picture adjoint. The rotational correlation rule pairs the
rotation matrices at zero and finite lag before spectral integration.

Evaluate the input cells in order in the notebook's own context. The
`spinAdjoint` rules distribute conjugation over sums and products and treat
members of `Parameters`, including the time lag, as real. The spherical
tensor rule reverses the component index with the phase factor (−1)ᵐ.
These identities are not general assumptions about unrelated complex
quantities in the kernel.
