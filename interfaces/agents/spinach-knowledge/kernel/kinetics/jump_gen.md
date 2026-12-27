# A directed jump between Zeeman substance blocks

Use `jump_gen` when a reaction specifies the product spin amplitudes rather than a list of matched atoms. For example, a spinless precursor can populate a particular coherent triplet state. Atom matching alone would populate a new, unmatched spin at identity.

Pass `[source target]` as one double row of one-based substance indices. The finite double matrix `jump` maps local source kets to target kets, with the square root of the channel rate included. For a column-stacked `zeeman-liouv` state the target receives `jump*rho*jump'`, while the source loses half the anticommutator of `jump'*jump` with its density matrix `rho`. These contributions cancel in the total trace, including when both indices coincide. A spin-free block has Hilbert dimension one.

Add independent channel generators, not their amplitudes. A single matrix transfers coherence between its allowed paths; summing the matrices before constructing the generator would introduce interference between independent channels. Apply the resulting sparse derivative as `1i*K` in the Liouvillian. The function neither reads reaction records nor appends to them: do not also count the same process in `kinetics`.
