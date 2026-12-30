# examples/giant_spin/case_studies/ho_twelfth_rank/dimer_exchange_types.m

- MATLAB implementation: [examples/giant_spin/case_studies/ho_twelfth_rank/dimer_exchange_types.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/giant_spin/case_studies/ho_twelfth_rank/dimer_exchange_types.m)

- Signature: `dimer_exchange_types()`
- Source: `examples/giant_spin/case_studies/ho_twelfth_rank/dimer_exchange_types.m`

## Purpose

Compares the pulsed-field magnetisation of an electron-spin dimer under four exchange tensors with the corresponding thermal-equilibrium magnetisation. The example reproduces Fig. 4 of [arXiv:2609.16352](https://arxiv.org/abs/2609.16352), including its colours, line styles, and plot limits. The setup is a single crystal at 0.2 K swept to 1 T at 10 T/ms; the reported calculation time is minutes.

## Physical interpretation

The two spins are S=1/2 with g=2. Each run uses one tensor: isotropic 0.2 cm^-1, Jxx-only, Jzz-only, or the antisymmetric tensor shown in the source. For the paper’s H=-2 S1·J·S2, store -2 icm2hz(J) in coupling cell {2,1}: its rows act on spin 1 and its columns on spin 2. Using {1,2} instead transposes J, leaving the three symmetric cases unchanged but reversing the antisymmetric exchange.

The isotropic and Jzz-only interactions commute with the Zeeman term and do not coherently mix Zeeman levels. In those cases population transfer is due to the spin-phonon dissipator. The Jxx-only and antisymmetric tensors mix Zeeman levels. The Jxx-only Hamiltonian still preserves the singlet, so its population can change only through the bath. Applying the adjacency mask directly to product states would leave the singlet dark, making the discrepancy from equilibrium more than a finite sweep-rate effect.

At 1 T the sweep/equilibrium moments in μ_B are approximately 0.00355/1.997 (isotropic), 0.612/1.983 (Jxx), 0.00339/1.999 (Jzz), and 1.611/1.896 (antisymmetric).

The bath is super-Ohmic (phonon_alpha=2), using the paper's lambda^2 I0 with lambda=10 cm^-1 and I0=1e-10 ps/rad, converted to rad/s units. Equation (10) assigns unit amplitudes between adjacent total-S_z projections in the coupled basis. With the Condon–Shortley singlet (|↑↓⟩ − |↓↑⟩)/√2, both the singlet and the central triplet couple to each polarised triplet. The example transforms this operator back to the product basis before calling crystal. The plotted observable is the total moment -2 S_z in μ_B.

## Calculation and output

The simulation uses the zeeman-hilb formalism and a crystal context with the labframe assumption. It computes a thermal-equilibrium curve at each field for comparison with the pulsed-field trajectory; the equilibrium values are retained in each result as `answers{n}.obs_eq`. The sweep uses 10 ns steps for 10^4 steps and records every tenth step. The plot overlays equilibrium (solid) and sweep (dashed) curves in red, blue, green, and orange for tensors 1–4, with field limits 0–1 T and magnetisation limits 0–2 μ_B. The legend distinguishes “J_n^dimer Equilibrium” and “J_n^dimer QME”.
