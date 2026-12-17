# Two coupled three-well rotors

[scan2kin2d](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/kinetics/scan2kin2d.m) requires three wells on each lower envelope and one regional minimum in each resulting sector of the torus. Minima include flat components with no lower neighbour in the eight surrounding directions. This is not a general nine-minimum landscape model.

States follow the two profile minima in increasing degrees modulo 360, first angle fastest. Jumps change one sector index. Within a pair of sectors the other angle may relax. On the periodic grid an edge joins consecutive samples along one axis and costs the higher endpoint energy. The path on a minimum spanning tree minimises the largest edge cost: removing its most expensive edge defines a cut no cheaper edge can cross. The resulting shared pass gives forward and reverse Eyring rates as in scan2kin1d.

A separable surface gives a Kronecker sum. Coupling can lower the barrier away from the fixed-angle path. This sampled approximation omits concerted changes of both sector indices and does not estimate dynamical prefactors or barrier entropy.
