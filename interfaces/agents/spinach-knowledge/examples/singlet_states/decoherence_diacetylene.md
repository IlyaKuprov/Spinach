# examples/singlet_states/decoherence_diacetylene.m

[Source](https://github.com/IlyaKuprov/Spinach/blob/main/examples/singlet_states/decoherence_diacetylene.m)

This calculation models diacetylene with two protons and four carbons (4,096-dimensional Liouville space). The spin data are imported from vacuum-DFT coordinates, shifts, couplings and CSAs; the source selects hydrogen and carbon (`1H` and `13C` in the log) and passes `[31.8 182.4]` to `g2spinach` as conversion arguments, without assigning units to those values. All dipolar couplings and CSA tensors enter the Redfield relaxation superoperator.

The magnetic field is 14.1 T. The model sets zero equilibrium, keeps relaxation in the lab frame, uses a 100 ps correlation time and sets both relaxation tolerances to 1e-5. It uses the complete, unapproximated `sphten-liouv` basis.

Both searches minimise `abs(lambda-1)` for eigenvalues of `R`. The first displays 20 eigenvalues after undoing the shift. The second passes two eigenvectors to `stateinfo` for spherical-tensor analysis. The stationary identity has distance one from the shift, closer than any decaying mode, and is not excluded. The two displayed modes therefore need not both decay. The quantity printed for the normalised central carbon singlet (spins 1 and 2) is the signed projection `S'*R*S`; its negative real part gives the initial loss rate of singlet overlap. These are model diagnostics; the source contains no reported numerical result, preparation pulse, gradient, storage-time trace or image reconstruction.
