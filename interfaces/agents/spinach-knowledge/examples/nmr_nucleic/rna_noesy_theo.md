# examples/nmr_nucleic/rna_noesy_theo.m

- Signature: `rna_noesy_theo()`
- Source: [examples/nmr_nucleic/rna_noesy_theo.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/nmr_nucleic/rna_noesy_theo.m)

## What this example models

This wrapper simulates a theoretical 1H-1H NOESY spectrum for the example RNA provided by Gerhard Wagner's group at Harvard University. It imports `example.pdb` and `example.txt` with `nuclacid`, excludes spins without chemical shift assignments, and lists exchangeable protons for deuteration: GUA:H1, GUA:H21, GUA:H22, CYT:H41, CYT:H42, URI:H3, ADE:H61, and ADE:H62. The unlabelled RNA model removes 13C and 15N but retains assigned deuterated sites alongside protons. Excitation and detection are on 1H.

The source sets the field to 17.62 T. Relaxation is Redfield, with `rlx_keep='kite'`, zero equilibrium, and `tau_c={3e-9}`. The basis uses `sphten-liouv`, `IK-1`, scalar-coupling connectivity, interaction level 5, and proximity level 3. Interaction/proximity cutoffs are 1.0 and 5.0. Krylov propagation and colorbar are disabled; propagator caching and greedy are enabled. Units for these numeric settings, including `tau_c`, are not stated in this wrapper. Zero track elimination is also explicitly enabled with `zte` in `sys.enable`.

## Sequence parameters and processing

The mixing parameter is `tmix=0.200`; the wrapper does not annotate its unit. It sets offset 3473, sweeps `[7500 7500]`, acquired points `[512 1024]`, zero-fill sizes `[1024 4096]` (4096 direct points by 1024 indirect points), a 1H spin label, and ppm axis labels. As in the source, the offset and sweep values are given without explicit units. The initial density operator is built from proton `Lz` using the default exact state construction.

The simulated signal is returned by `liquid(spin_system,@noesy,parameters,'nmr')`. The cosine and sine components are squared-cosine apodised. The two FIDs are Fourier transformed separately along dimension 1 (F2) with `zerofill(2)` points. After `fftshift`, only the real part of each transform is retained. The States combination `f1_cos-1i*f1_sin` is Fourier transformed along dimension 2 (F1) with `zerofill(1)` points and shifted with `fftshift`. The plot shows the negative real part.

## Scope and limits

The wrapper calls the sequence through `@noesy` but does not provide its internal pulse, gradient, or receiver-phase details; those are not inferred. Its comment estimates hours of calculation; that is not a measured runtime. This is a simulation driven by supplied RNA structure/assignment files, not a readout of an experimental spectrum. Source comments credit Shunsuke Imai, Scott Robson, Gerhard Wagner, Zenawi Welderufael, and Ilya Kuprov.
