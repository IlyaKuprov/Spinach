# experiments/fieldsweep.m

- Signature: [spec,parameters]=fieldsweep(spin_system,parameters)

## Purpose and physical scope

Computes a simulated field-swept powder EPR spectrum by locating spin transitions at a fixed microwave frequency and integrating their orientation-dependent contributions over a spherical powder grid. The transition Hamiltonians come from the supplied Spinach system; electron-nuclear hyperfine effects appear only if represented in that system. This routine is not an ESEEM or ENDOR pulse sequence and does not calculate a measured spectrum.

## Inputs and parameters

- parameters.grid: initial spherical grid name. The source recommends a non-symmetric grid to avoid transition degeneracies and gives rep_2ang_100pts_sph as a starting example.
- parameters.spins: one-element cell array naming the spin coupled to the microwave field; the source example is {'E'}.
- parameters.mw_freq: microwave frequency in Hz.
- parameters.fwhm: Lorentzian line full width at half maximum in tesla.
- parameters.window: two-element field interval [Bmin Bmax] in tesla.
- parameters.npoints: number of field samples.
- parameters.tm_tol: absolute threshold for squared microwave matrix elements; 0.01 is the source's suggested starting value.
- parameters.rspt_order: required in all formalisms. In Hilbert space start with order 2 or use Inf for exact diagonalisation.
- parameters.rho0: optional Hilbert-space density matrix or callback `rho0(B,alpha,beta,gamma)` returning one (field in tesla, Euler angles in radians). The diagonal in the energy eigenbasis gives the populations whose differences weight the lines. The default is thermal equilibrium. Both Liouville formalisms solve a generalised eigenproblem, ignore rho0 and rspt_order, and use unit population differences. Their bare squared transition moments can be compared directly with Hilbert space; line intensities additionally require matching population differences.
- parameters.int_tol: powder-integration tolerance; the source gives no numeric setting. A density supplied in `rho0` contains the reciprocal of the Hilbert dimension; in Hilbert space `fieldsweep` divides the tolerance by the same dimension internally, so the input does not change with the spin system or the formalism. Without `rho0` the tolerance is used as given. The returned parameters keep the value that the user supplied.
- Spinach system field: set the system magnetic field to 1 tesla, irrespective of the sweep window, as required by the source.

## Calculation and returned axes

The function obtains coupling and Zeeman Hamiltonian terms, constructs the unweighted microwave Lx operator (Hilbert matrix or Liouville vector) with `coil_state` for the selected spin, obtains the named or explicit spherical grid, and forms its convex hull. It builds parameters.b_axis as linspace(window(1),window(2),npoints). At each grid vertex it calls eigenfields for the specified microwave frequency and orientation; it then integrates contributions triangle by triangle with the recursive Voitlander integrator and sums the triangle spectra. The source describes the line shape as Lorentzian.

The first output spec is the field-sampled spectrum, with its field coordinates in the returned parameters.b_axis (tesla). The second output is the updated parameter structure, including that axis; the source signature does not return b_axis as a separate first or second output.

## Scope and limitations

This is a computational powder integration over a finite spherical grid, with a potentially expensive eigenfields calculation. The source's example settings are starting points, not validated accuracy guarantees; increase grid density or adjust tolerances as required by convergence. In Hilbert space use rspt_order=Inf when exact diagonalisation is desired instead of the suggested perturbative order 2. The function must be called directly, without an experiment context.

Source: https://github.com/IlyaKuprov/Spinach/blob/main/experiments/fieldsweep.m

## Explicit spherical grids

`parameters.grid` may be a grid name or a scalar structure with `alphas`, `betas`, `gammas`, and `weights`: non-empty, finite, real numeric vectors of equal length, with angles in radians. The `betas` and `gammas` fields must be column vectors; `alphas` and `weights` may be row or column vectors. Row-oriented beta or gamma vectors, including mixed layouts, are rejected by `fieldsweep` input validation. For a structure, `betas` and `gammas` replace only the disk-loaded arrays. Both input forms then use the same convex hull, eigenfield calculations, adaptive subdivision, and triangle integration. As in the named-grid path, this algorithm does not use the supplied alpha angles or node weights.

The regression compares an anisotropic named grid with its identical explicit structure, including modified unused alpha/weight fields. Spectra and field axes agree exactly. Profiling confirms recursive Voitlander subdivision beyond the initial convex-hull cells.
