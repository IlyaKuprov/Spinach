# kernel/kinetics/flow_gen.m

- Signature: `F=flow_gen(spin_system,parameters)`
- Direct MATLAB source: [`kernel/kinetics/flow_gen.m`](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/kinetics/flow_gen.m)
- Existing Wiki: [`flow_gen.m`](https://spindynamics.org/wiki/index.php?title=flow_gen.m)

## Purpose

Builds a sparse spatial-motion generator on the Voronoi mesh in `spin_system.mesh`, combining mesh advection and optional diffusion.

## Inputs and domain

`spin_system.mesh` must contain `idx` and `vor`; the implementation also uses active-cell and triangle indices, Voronoi vertices/cells/weights, mesh coordinates `x,y`, and velocity components `u,v`. `parameters.diff` is a finite, non-negative, real scalar diffusion coefficient in m^2/s; it defaults to zero. The guard checks the enclosing mesh structures and diffusion value but does not check the required cell count `mesh.vor.ncells=numel(mesh.vor.cells)`.

Cell `k` uses the polygon `mesh.vor.cells{k}` and area `mesh.vor.weights(k)`. Its parent vertex is `j=mesh.idx.active(k)`: sample the coordinates at `mesh.x(j),mesh.y(j)` and the velocity at `mesh.u(j),mesh.v(j)`.

## Transfer calculation and units

For cell `k` and a neighbour `m` sharing exactly two Voronoi vertices, let `A_k` denote the area of cell `k`, `b` the shared-edge length, `d` the distance between the parent vertices and `u` the mean velocity projected onto the unit normal from `k` to `m`. The rate of transfer of **amount** from `k` to `m` per unit amount in `k` is

`B(m,k) = (b/A_k) (max(u,0) + parameters.diff/d)`.

Only the donor contributes the advective term; diffusion acts in both directions. The opposite transfer uses `−u` and area `A_m`.

With lengths in metres, velocity in m/s, and diffusion in m^2/s, both contributions have units s^-1. This is a spatial generator, not a frequency-domain line shape; the routine does not convert Hz to angular frequency or vice versa.

## Assembly and output

The directed contributions are assembled into an `ncells×ncells` sparse matrix `B`. The code subtracts each column sum on the diagonal, then applies Voronoi-weight scaling:

`F = diag(1./weights) * (B - diag(sum(B,1))) * diag(weights)`.

The returned `F` acts on concentrations, one per Voronoi cell. The conserved amount is `weights.'*concentrations`, so `weights.'*F` vanishes even when the unweighted column sums do not.

## Construction guards

Only pairs sharing exactly two Voronoi vertices enter the local transfer calculation. Missing mesh, indexing, or Voronoi structures and an invalid diffusion value raise source-defined errors. Mesh geometry and field consistency beyond these explicit checks are not asserted here.
