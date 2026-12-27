# Nearest-neighbour local CCE family

`kernel/cce/lcce_compile.m` forms one size-*o* proton neighbourhood per
file-order proton and deduplicates unordered sets. Every subset contributes
its irreducible correlation once, as does any extra pair inside the inclusive
distance cutoff. This is not a connected-subgraph expansion: adding a
short pair need not add a triple containing it.

Neighbourhoods and cutoff pairs use direct distances, so periodic systems
(nonempty `inter.pbc`) are rejected.

For each retained set S the raw-echo power is
`1 − sum(power(T) for strict supersets T)`. Descending size therefore
removes many exact cancellations before doing any quantum dynamics.
The first proton generating each distinct top cluster is retained for
radial attribution; additional cutoff pairs have no generating proton.
The isolated-spin echo is one in this ideal experiment, so singletons
need no raw evaluations. Compile separately for each local order.
