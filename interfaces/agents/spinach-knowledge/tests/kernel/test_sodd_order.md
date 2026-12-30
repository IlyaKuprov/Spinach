# tests/kernel/test_sodd_order.m

For an electron and a proton separated along the XZ bisector, the bare dipolar XZ and ZX entries are equal. With `sodd` enabled, the electron g tensor scales the coefficients of SzIx and SxIz by gzz and gxx respectively, relative to the free-electron g factor. Projecting the assembled laboratory Hamiltonian onto Pauli products checks both coefficients independently of the internal tensor storage convention.
