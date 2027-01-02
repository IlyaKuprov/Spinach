# CWDM sequence probes

`test_cwdm_sequences` exercises the seven reviewed sequence paths. It checks finite zero-population relaxation rates, linear concentration scaling of the ENDOR signal, concentration-independent microwave operators, linear concentration scaling of 2D/3D PRESS phantoms, and both 3D imaging acquisitions on homogeneous grids. At zero stored concentration the rendered slice must retain a surface for every populated plane in each of the three directions. The imaging input density and receiver are held fixed when stored concentrations change. This isolates the geometry contract; it is not a powder or spatial convergence test.

For an isolated electron–proton pair at zero evolution generator, the ENDOR signal is a quarter of the hyperfine coupling in rad/s, times the concentration, in both Liouville bases and from Hilbert input.

Unweighted operator-vector calls use the three-argument `coil_state` API.
