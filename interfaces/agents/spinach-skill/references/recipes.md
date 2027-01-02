# Starting points by physical problem

## Contents

- [Index of `examples/`](#index-of-examples)
- [Optimal-control case studies](#optimal-control-case-studies)
- [Liquid-state NMR, one dimension](#liquid-state-nmr-one-dimension)
- [Liquid-state NMR, homonuclear 2D](#liquid-state-nmr-homonuclear-2d)
- [Liquid-state NMR, heteronuclear 2D](#liquid-state-nmr-heteronuclear-2d)
- [Proteins and nucleic acids](#proteins-and-nucleic-acids)
- [Solid-state NMR, static powder and MAS](#solid-state-nmr-static-powder-and-mas)
- [Quadrupolar nuclei and NQR](#quadrupolar-nuclei-and-nqr)
- [EPR, field-swept and CW](#epr-field-swept-and-cw)
- [EPR, pulsed: ESEEM, HYSCORE, ENDOR](#epr-pulsed-eseem-hyscore-endor)
- [DEER](#deer)
- [DNP](#dnp)
- [PHIP and SABRE](#phip-and-sabre)
- [Radical pairs, magnetic field effects, CIDNP](#radical-pairs-magnetic-field-effects-cidnp)
- [Relaxation studies](#relaxation-studies)
- [Chemical kinetics and exchange](#chemical-kinetics-and-exchange)
- [MRI, imaging, flow and diffusion](#mri-imaging-flow-and-diffusion)
- [Optimal control](#optimal-control)
- [Radiation damping and shared-coil feedback](#radiation-damping-and-shared-coil-feedback)
- [Fitting to experimental data](#fitting-to-experimental-data)
- [Singlet states](#singlet-states)
- [Zero-field and low-field NMR](#zero-field-and-low-field-nmr)
- [Paramagnetic NMR and partial alignment](#paramagnetic-nmr-and-partial-alignment)
- [Giant spin, lanthanides and molecular magnets](#giant-spin-lanthanides-and-molecular-magnets)
- [Tensor visualisation, quantum technology, fundamentals](#tensor-visualisation-quantum-technology-fundamentals)
- [Exporting NMR and EPR data](#exporting-nmr-and-epr-data)

Paths are relative to the Spinach repository root. Every simulation follows the
seven-part shape given in `SKILL.md`; what changes between problem classes is
the context, the assumptions string, the basis, the pulse sequence, and the
processing chain. Skeletons use placeholders of the form `<...>` with the input
unit stated. Fill them from literature, experiment, or a quantum chemistry
calculation, never from plausibility.

## Index of `examples/`

| Directory | Physics |
|---|---|
| `benchmarks` | GPU, parallel and polyadic performance probes |
| `dnp_liq` | Overhauser DNP in liquids, CW microwaves |
| `dnp_mas` | MAS-DNP solid and cross effect |
| `dnp_sol` | Static solid DNP: field/frequency scans, CP, pulsed schemes |
| `esr_liq_pulsed` | Tumbling EPR: FFT pulse-acquire, ENDOR, radical relaxation |
| `esr_sol_pulsed` | Pulse EPR in solids: ESEEM, HYSCORE, DEER, RIDME, SIFTER, ENDOR |
| `esr_sol_swept` | CW and field-swept EPR powder spectra |
| `extremes` | Very large or highly symmetric systems; stress tests |
| `fitting` | Least-squares fitting of experimental spectra |
| `fundamentals` | State-space restriction, symmetry, strong coupling, PFG, spin locking |
| `giant_spin` | Lanthanide and high-spin Hamiltonians, Stevens operators, magnetisation |
| `imaging` | MRI: echoes, phase encoding, EPI, PRESS, spiral, diffusion weighting |
| `karplus_curves` | Karplus coefficients from DFT dihedral scans |
| `kinetics` | Chemical exchange, flux, hyperpolarisation relay, MAS exchange |
| `liquid_crystals` | RDCs from a user-supplied order matrix |
| `microfluidics` | Flow, diffusion, reaction and NMR on a finite-element mesh |
| `nmr_diffusion` | Diffusion, flow and slosh solvers |
| `nmr_liquids` | Pulse-acquire, COSY, HSQC/HMQC/HMBC, NOESY/ROESY, TOCSY, DEPT/INEPT |
| `nmr_metabol` | Metabolite proton spectra from the GISSMO database |
| `nmr_nucleic` | RNA HSQC and NOESY from PDB plus a shift table |
| `nmr_overtone` | Nitrogen-14 overtone NMR (MAS, DOR, CPMAS, DANTE) |
| `nmr_paramag` | Pseudocontact shift, Curie relaxation, DFT spin density |
| `nmr_proteins` | Triple resonance and protein HSQC/NOESY from PDB plus BMRB |
| `nmr_solids` | Static powder patterns, MAS in three formalisms, CP, MQMAS, DOR, REDOR |
| `nmr_spen` | Spatially encoded and ultrafast NMR: UF-COSY, UF-DOSY, PSYCHE |
| `nmr_stochastic` | Primas-style stochastic-excitation NMR; GPU-heavy |
| `nmr_zerofield` | ZULF NMR: zero, Earth, small field, field drop |
| `nqr` | Pure NQR and NQR nutation, powder |
| `optimal_control` | GRAPE, LBFGS and Newton pulse optimisation, state transfer |
| `parahydrogen` | PHIP: PASADENA, ALTADENA, SABRE, ortho-deuterium |
| `quantum_tech` | Spin-cavity QED: Jaynes-Cummings, Purcell, transmons, STIRAP |
| `relaxation_theory` | Redfield superoperators, mechanisms, cross-correlations, TROSY, SLE |
| `shaped_pulses` | Gaussian, chirp, Q5, SLR, VG, fixed-point pulse propagation |
| `singlet_states` | Long-lived singlets: M2S/S2M, decoherence, singlet imaging |
| `spin_chemistry` | Radical-pair singlet yields, yield anisotropy, CIDNP |
| `standard_systems` | Data only: shared Gaussian, ORCA, CASTEP, SpinXML inputs |
| `visualisation` | 3D rendering of shielding, EFG and hyperfine tensors |

## Optimal-control case studies

The `Lindale_arXiv_2026` case study compares HADES with LBFGS-GRAPE on an alanine methyl group under MAS. Each example is one self-contained file without arguments, and the original coil and powder tables are bundled with them. `alanine_timing()` measures the cost of the three ensembles; `alanine_64p_cs()` ends with the chemical shift response map of its HADES pulse.

The model in those examples shows how to enter interaction tables from another package: `euler_inv` converts passive Euler angles to active ones, `anas2mat` builds shift tensors from anisotropy and asymmetry, and axial dipolar tensors go in through `inter.coupling.eigs` and `inter.coupling.euler`. Drift Hamiltonians for a spinning sample come from `rotor_orient(Q,rotor_axis,euler_angles,rotor_phases)`, the spinning counterpart of `orientation`: it returns the anisotropic part for one crystallite at any list of rotor phases (crystallite orientation in the rotor frame, then the turn around the rotor axis, then the tilt of the axis into the laboratory frame, as in the `'rotor'` frame of `rotor_stack`), and the isotropic part is added by the caller. Unlike `orientation`, it does not symmetrise its output, because the solid effect components `se_dnp_h+` and `se_dnp_h-` are not Hermitian; `rotor_stack` and `mas_drifts` both call it. The phases may be slice midpoints for piecewise-constant pulses or slice edges for two-node integrators, with any initial rotor phase. A package that tilts its rotor by minus the polar angle around laboratory Y is matched, for secular Hamiltonians, by adding π to the rotor phase.

For deposited BEBOP/BIBOP and universal-rotation waveforms with offset–RF maps, use `examples/optimal_control/case_studies/Kobzar_JMR_2004/bebop_bibop_profiles.m` and `examples/optimal_control/case_studies/Kobzar_JMR_2012/ur180_profiles.m`. For a physical inverse-radius RF distribution, use `examples/optimal_control/case_studies/Skinner_JMR_2011/toroid_oc_optim.m` with its numerically simulated rectangular-pulse benchmark in the same folder. The retained `Tosner_JMR_2009` scripts are illustrative variants, not numerical reproductions.

For the RLC response from `restrans`, use the returned `dt` to time the output samples. The circuit grid fits the full pulse duration, so its spacing can differ from the nominal `pi/(16*omega)` before downsampling.

## Liquid-state NMR, one dimension

`nmr_liquids/pa_strychnine.m` is the reference for a real molecule: spin system
from the built-in `strychnine()` database, `IK-2` basis with scalar-coupling
connectivity, line widths from a Redfield superoperator rather than apodisation
alone. `fundamentals/strong_coupling.m` is the same experiment on two
hand-entered spins. To move to a new molecule, replace the `[sys,inter]` block
and re-place `parameters.offset` and `parameters.sweep`; everything after
`create` usually survives. `nmr_metabol/molecule_a.m` imports instead with
`gissmo2spinach('<file>.xml',1)`.
Check the imported shifts in Hz against the acquisition window. For example,
`nmr_metabol/molecule_b.m` centres a 5000 Hz sweep at 2500 Hz to include
the methyl singlet at 895.66 Hz without folding.

For direct propagation as in `relaxation_theory/inv_rec_2.m`, apply
`frqoffset(spin_system,H,parameters)` to the NMR Hamiltonian before adding
relaxation. Passing the offset to `plot_1d` alone labels the axis but cannot
prevent folding. The `liquid` context already applies the offset.

## Liquid-state NMR, homonuclear 2D

`nmr_liquids/noesy_strychnine.m`, `cosy90_strychnine.m`, `tocsy_sucrose.m`,
`roesy_strychnine.m`. NOESY starts from thermal equilibrium and so carries
`parameters.needs={'rho_eq'}` with `inter.equilibrium='IME'` and a temperature;
COSY does not. NOESY also needs `bas.prox_level={3}` rather than `{1}`, because
cross peaks come from through-space correlations that scalar-coupling
connectivity does not reach. States quadrature reconstruction:

```matlab
fid=liquid(spin_system,@noesy,parameters,'nmr');
fid.cos=apodisation(spin_system,fid.cos,{{'sqcos'},{'sqcos'}});
fid.sin=apodisation(spin_system,fid.sin,{{'sqcos'},{'sqcos'}});
f1_cos=real(fftshift(fft(fid.cos,parameters.zerofill(2),1),1));
f1_sin=real(fftshift(fft(fid.sin,parameters.zerofill(2),1),1));
spectrum=fftshift(fft(f1_cos-1i*f1_sin,parameters.zerofill(1),2),2);
plot_2d(spin_system,-real(spectrum),parameters,20,[0.01 0.1 0.01 0.1],2,256,6,'both');
```

The leading minus is the NOESY sign convention; HSQC-type spectra omit it.

For a double-quantum F1 and single-quantum F2 on the same channel, as in `crazed_test`, keep the scalar carrier offset for acquisition. Before calling `plot_2d`, set `parameters.offset=[2*parameters.offset parameters.offset]` to restore the carrier contribution for each coherence order.

## Liquid-state NMR, heteronuclear 2D

`nmr_liquids/hsqc_strychnine.m` differs in two ways: echo/antiecho rather than
States quadrature, and a split into natural-abundance isotopomers.

```matlab
spin_system=create(sys,inter);
subsystems=dilute(spin_system,'13C');
spectrum=zeros(parameters.zerofill(2),parameters.zerofill(1),'like',1i);
parfor n=1:numel(subsystems)
    subsystem=basis(subsystems{n},bas);          % basis inside the loop
    fid=liquid(subsystem,@hsqc,parameters,'nmr');
    fid.pos=apodisation(spin_system,fid.pos,{{'sqcos'},{'sqcos'}});
    fid.neg=apodisation(spin_system,fid.neg,{{'sqcos'},{'sqcos'}});
    f1_pos=fftshift(fft(fid.pos,parameters.zerofill(2),1),1);
    f1_neg=fftshift(fft(fid.neg,parameters.zerofill(2),1),1);
    spectrum=spectrum+fftshift(fft(f1_pos+conj(f1_neg),parameters.zerofill(1),2),2);
end
```

By default, `dilute` retains one carbon-13 per subsystem. The spin counts
are equal, but the coupling graphs can differ, so build each basis in the loop.
`parameters.spins` is ordered `{<F1 channel>,<F2 channel>}` and `parameters.J`
is the working one-bond coupling in hertz that sets the INEPT delays. Siblings:
`hmqc_strychnine.m`, `hmbc_sucrose.m`, `hetcor_strychnine.m`,
`inept_strychnine.m`.

## Proteins and nucleic acids

`nmr_proteins/hsqc_ubiquitin_a.m` imports with
`[sys,inter]=protein('<file>.pdb','<file>.bmrb',options)`, where
`options.pdb_mol` is the model index, `options.noshift='delete'` drops spins
with no assigned shift, and `options.select` (`'backbone-hsqc'` and similar) is
what makes a protein tractable by discarding spins the experiment cannot see.
The basis is `IK-1` with `bas.connectivity={'scalar_couplings'}`;
`sys.tols.inter_cutoff` (Hz) and `sys.tols.prox_cutoff` (Angstrom) prune weak
couplings. Triple-resonance sequences come in pairs, a minimal four-spin
version and a full-protein version: `hnco_simple.m` and `hnco_ubiquitin.m`,
`hnca_simple.m` and `hnca_gb1.m`, plus `hncoca_simple.m` and `hcanh_simple.m`.
Start from the `_simple` file, confirm peak positions, then swap in
`protein()`. Three-dimensional experiments return four quadrature components
(`fid.pos_pos`, `pos_neg`, `neg_pos`, `neg_neg`), transformed along F3, then
F2, then F1, and plotted with `plot_3d`. RNA is the same pattern with
`nuclacid()`, see `nmr_nucleic/rna_hsqc_theo.m`. Set `parameters.J` to the
target one-bond coupling in Hz, not half of it: at 90 Hz the HSQC echoes
suppress transfer for an isolated 180 Hz C–H pair.

For the measured data in `hnco_ubiquitin_expt.m`, each indirect axis
interleaves quadrature partners. Reshape each such axis into component
and time dimensions before apodisation. Use `{}` on the component axes:
`{'none'}` would still halve just the first partner.

## Solid-state NMR, static powder and MAS

`nmr_solids/static_powder_csa.m` is the shortest complete powder simulation:
anisotropic shielding as eigenvalues plus Euler angles, the `powder` context,
a named grid.

```matlab
inter.zeeman.eigs={[<xx> <yy> <zz>]};    % ppm
inter.zeeman.euler={[<a> <b> <g>]};      % radians
sys.disable={'trajlevel'}; bas.projections={+1};
parameters.grid='rep_2ang_6400pts_sph';
fid=powder(spin_system,@acquire,parameters,'nmr');
```

`bas.projections={+1}` is safe because a single-quantum spectrum needs one total
projection block; `trajlevel` analysis is meaningless per orientation. Grid
choice is a convergence parameter: refine until the pattern stops moving.

The directory is a deliberate matrix, each system appearing as a
`static_powder_*` file and `_fplanck`, `_floquet`, `_gridfree` MAS variants for
CSA, dipolar, quadrupolar, alanine, glycine, sucrose and tryptophan; compare
`mas_powder_csa_fplanck.m` against `mas_powder_csa_gridfree.m` for two
formalisms on identical physics. `singlerot` (Fokker-Planck) is the default and
adds `parameters.rate` (Hz, sign sets the rotation sense),
`parameters.axis=[sqrt(2/3) 0 sqrt(1/3)]` for the magic angle, `parameters.max_rank` and a
Lebedev grid; rank and grid are both convergence parameters and must be raised
together. `gridfree` takes the same three but no grid, `doublerot` handles DOR.
Cross polarisation is `cp_powder_static_nh.m` and
`cp_contact_mas_nh_fplanck.m`; recoupling is `redor_curve.m` and
`pdsd_simple.m`.
For static PISEMA, `pisema_tilt.m` compares aligned and tilted nitrogen–proton
pairs with `crystal(spin_system,@pisema_trace,parameters,'nmr')`. Set
`parameters.spins={'15N','1H'}`, supply the unrotated state and nitrogen
RF amplitude in Hz, and let the sequence apply the tilt and both FSLG
segments. The proton receiver samples at time zero and after each cycle.
Use `sr26_relay.m` for signed direct versus relayed transfer under SR26 and S3.
It calls `singlerot` with `relay_echo`: specify a finite, non-zero MAS rate
and a rotor-synchronised recoupling block for the two arms on either side
of the total double-quantum filter.
Use `examples/nmr_solids/tsar_matching.m` for signed terminal PAIN-CP,
PAR, and PSPAR matching maps over independent heavy-spin and proton RF
amplitudes. Pass `@tsar` to `singlerot` in `zeeman-hilb` and set
`parameters.ticks` to the number of propagation ticks per rotor period.
For both TSAR and windowed LG4, supply `rho0` from `state` and `coil` from
`coil_state`. Detection takes the trace overlap without further scaling.
The direct-only and proton-mediated PAIN-CP panels isolate
different dipolar links; their signals do not add up to the full map.
`pdsd_simple.m`. For TEDOR, `tedor_filter.m` demonstrates the ZF element
mask and signed receiver cycle as distinct selections. The `tedor` callback
also supports direct heteronuclear acquisition with one FID column per
mixing count. Specify `parameters.npoints` for direct acquisition only.
`pdsd_simple.m`. For R- and S-RESPDOR, use `respdor_pair.m` with the
Liouville-space `singlerot` callback `respdor`. Read the complex
reference, irradiated echo, and difference from the three output rows;
columns follow the requested cycle counts. Divide the difference by the
reference only after complex powder averaging, masking unresolved points.
`pdsd_simple.m`. For DIPSHIFT, use `dipshift_pair.m` with `singlerot`
and `@dipshift`. Compare finite X,Y pulses to zero-width X,Y pulses on the
same timing schedule, not to the distinct X-only sequence. The complex
output is indexed by pulse displacement, not directly acquired time.

For coherent windowed LG4 homonuclear decoupling under MAS, use
`singlerot(spin_system,@wlg4,parameters,'nmr')` in Zeeman Hilbert space.
Specify one isotope in `parameters.spins`, transverse RF in `parameters.rf`
(Hz), and the free window and maximum integration step in `parameters.window`
and `parameters.max_step` (seconds). Set the initial density matrix, detection
operator, and sample count in `rho0`, `coil`, and `npoints` of `parameters`.
The first sample follows two full-turn pulses and one free window.
`examples/nmr_solids/windowed_lg.m` varies the RF and window independently
and reports the dominant magnitude peak width on the unscaled frequency axis.

For coherent periodic FIDs use `periodic_acquire` with Hilbert-space
`singlerot`. It assumes coherent, piecewise-constant ticks and a dwell that
is a whole number of ticks. Only the within-period positions actually sampled
need stored prefix propagators; at whole-period dwells this is just the
identity. `periodic_mas_trace.m` compares `step` propagation and rotor-grid
refinement at fixed acquisition dwell.

For coherent periodic FIDs use `periodic_acquire` with Hilbert-space
`singlerot`. It assumes coherent, piecewise-constant ticks and a dwell that
is a whole number of ticks. Only the within-period positions actually sampled
need stored prefix propagators; at whole-period dwells this is just the
identity. `periodic_mas_trace.m` compares `step` propagation and rotor-grid
refinement at fixed acquisition dwell. For discrete periodic spectra use
`periodic_lines` with `sum_up=false`; it needs every tick boundary, and the
line frequencies are folded to the tick Nyquist interval.

For a sequential lab-frame rotor-axis jump, use `das_two_angle.m`.
It keeps each crystallite and rotor phase continuous across the jump.
The five-harmonic phase integral applies to this commuting spin-1/2 CSA
model, not to general noncommuting Hamiltonians or nested-rotor DOR.

For a direct single-crystal MAS route check, run
`examples/fundamentals/mas_fplanck_slices.m`. It compares midpoint-sliced
`rotor_stack` evolution against `singlerot` in Fokker–Planck Liouville
space while independently refining slice count and rotor rank. The cases
are phase-sensitive `13C` L+ to Lz transfer under RF and the central
transition of strongly quadrupolar `27Al` with third-order rotating-frame
correction. For a positive rotor rate the FP phase delta moves toward
decreasing phase; start sliced sampling at the negative half-step and
visit rotor-stack phases in reverse order. The test asserts agreement of
normalised complex signals and checks that the third-order term is nonzero. This is not a test of powder averaging, the complete
satellite manifold, or optimal-control gradients.

For a powder-average route check, run
`examples/fundamentals/mas_fplanck_powder.m`. It uses the same weighted
Lebedev crystallite grid for both routes, averaging rotor start phase
explicitly in the sliced route and through the uniform FP phase state in
`singlerot`. Evolve exactly one full period when visiting an entire
rotor stack; refine FP rank, midpoint slices, and rotor-phase quadrature
separately. The finite-grid CSA test does not cover quadrupolar powder
satellites or optimal-control gradients.

To switch a scalar interaction during an experiment, see
`examples/nmr_solids/interaction_switch.m`. It uses a Hamiltonian for each
physical setting, acquires with `evolution`, and passes the final density
matrix of one interval into the next with `step`. The comparison uses the
accumulated J-on time, not the time since the last switch.

## Quadrupolar nuclei and NQR

Quadrupolar coupling is a self-coupling on the diagonal of the coupling cell
array, built by `eeqq2nqi` (`nmr_solids/static_powder_nqi_a.m`):

```matlab
inter.coupling.matrix{n,n}=eeqq2nqi(<e2qQ/h, Hz>,<eta>,<spin quantum number>,...
                                    [<a> <b> <g>]);   % Euler angles, radians
```

Half-integer central-transition work is `mqmas_nqi.m`, under MAS use
`mas_powder_nqi_fplanck.m` and siblings, and `rframe_nqi_dante.m` covers
second-order rotating frames and DANTE excitation. Pure NQR sets `sys.magnet=0`
and relies entirely on the quadrupolar tensor (`nqr/pure_nqr_nitrogen.m`);
nitrogen-14 overtone detection is `nmr_overtone/mas_glycine_1.m`.

For `overtone_dante`, `average(...,'matrix_log')` refines the time-ordered
period propagator, not the logarithm branch. Compare quasienergies modulo
`abs(omega)`; near a phase of π, compare period maps rather than expecting
continuous eigenvalues across the branch cut.

## EPR, field-swept and CW

For fixed-field orientation selection, use `epr_orisel_grid` and inspect
`examples/esr_sol_swept/qband_orisel_demo.m`. Its microwave frequency is
34 GHz and its three fields are 1.2097, 1.2112, and 1.2162 T.
`bandwidth_EPR` is the Gaussian intensity-profile FWHM in Hz, with unit
area (profile units Hz^-1); it is not a pulse-amplitude bandwidth. `epr_orisel_transitions`
returns unnormalised transition-weighted responses; `epr_orisel_grid`
applies quadrature weights once and returns a unit-sum selected grid
for `powder`. `plot_orisel` displays distinct full-sphere directions
with visible axes. Row selection is a high-field electron-mS labelling
approximation, not exact state tracking in strongly mixed systems.

For thermal field sweeps use `zeeman-hilb` and omit `rho0`: Boltzmann
populations are evaluated at the resonant field. The Liouville eigenfield
pencil uses unit population differences, not a Gibbs density.

`esr_sol_swept/fieldsweep_nitroxide.m` is the canonical CW powder calculation.
It uses no context: `fieldsweep` is its own driver, works in `zeeman-hilb`, and
`sys.magnet` must be `1` because the real field is in `parameters.window`.
The microwave operator is bare. `tm_tol` is an absolute cutoff on its
squared transition matrix elements. The Liouville eigenfield pencil
uses unit population differences, not thermal populations or `rho0`.
The integration tolerance is absolute. When `rho0` is supplied in Hilbert
space, `fieldsweep` accounts for the reciprocal Hilbert dimension of the
density internally; do not scale `int_tol` in the input. `intensity_cutoff`
in orientation selection follows the same rule, and acts before the grid
weights are normalised.

```matlab
sys.magnet=1;                                  % must be 1 for a field sweep
inter.zeeman.matrix{1}=<3x3 g-tensor, dimensionless>;
inter.coupling.matrix{1,2}=<3x3 hyperfine tensor, Hz>;
parameters.mw_freq=<microwave frequency, Hz>;
parameters.fwhm=<line width, tesla>;
parameters.window=[<lower> <upper>];           % tesla
parameters.rspt_order=Inf;                     % exact, not perturbative
parameters.rho0=-state(spin_system,'Lz','E');  % high-temperature approximation
parameters.int_tol=10;                         % nitroxide example
[spec,parameters]=fieldsweep(spin_system,parameters);
```

Hyperfine couplings quoted in gauss must pass through `gauss2mhz` and then be
multiplied by `1e6` to convert MHz to Hz; millitesla values can pass through
`mt2hz` directly. Liquid-phase FFT EPR is
`esr_liq_pulsed/pulse_acquire_methyl.m`, using `liquid` with `'esr'`
assumptions and a common line width. Slow tumbling needs the stochastic
Liouville equation: `relaxation_theory/sle_esr_nitroxide_1.m`.

For microwave saturation in tumbling nitroxides, use `gridfree` with
`@slowpass` and `parameters.mode='saturated'`. The three
`esr_sol_swept/sle_esr_sat_*.m` examples use `chemshifts` on the compiled
spin system to centre the field axis at the isotropic resonance. Use
thermalised relaxation, sphten-liouv, and a basis retaining longitudinal
and both transverse orders. `parameters.irr_powers` is one non-negative
nutation frequency in Hz, not microwave power in watts. The output is an
unscaled complex stationary expectation; `rho0` is ignored. Neither the
linear mode's FFT scaling nor its zero-equilibrium relaxation convention
carries over. This solver supports spin-only and uniform-equilibrium
gridfree inputs, not general MOMD orienting potentials or population-changing
chemistry.

## Same-coil nutation curves

Use `[freq,distr]=nutation_dist(curve,dt,lambda)` with the dwell time in
seconds. Compare populations by integrating the density over rad/s, not
by comparing raw amplitudes: reciprocity suppresses slow components.
The median sine power estimates the background when most bins are off
peak. Check that the grid spans the expected bands; even then, noise and
regularisation can bias the populations.

## EPR, pulsed: ESEEM, HYSCORE, ENDOR

`esr_sol_pulsed/eseem_nitroxide_powder.m` runs `powder` with `@eseem` and
`'esr'` assumptions, starting from `Lz` on the electron, detecting `L+`, with
`parameters.pulse_op` an `Ly` operator and `parameters.screen` the
destination-state screen that prunes the propagation. Apodisation is applied to
`mean(fid)-fid`: subtracting the mean removes the unmodulated component so the
envelope modulation is visible, and this step is specific to ESEEM.

For stimulated-echo ESEEM, see `esr_sol_pulsed/eseem_3p_powder.m`: call
`powder` with `@eseem_3p` and `'esr'` assumptions on a complete Liouville basis.
Supply a prepared transverse electron state; only the two 90° pulses flanking
storage are explicit. Use `parameters.pulse_duration=0` for hard pulses or a
positive duration in seconds for rectangular pulses. Supply carrier offsets in Hz
to the static context. Average the complex echoes over orientations and carrier
offsets before taking the plotted quadrature.

Two-dimensional correlation is `hyscore_nitroxide_powder.m` and echoes are
`hpa_nitroxide_powder.m`. The Mims ENDOR powder average
(`endor_mims_nox_powder.m`) uses ideal hard pulses. The Davies powder average
(`endor_davies_nox_powder.m`) models orientation selection with explicit soft
pulses and is expensive; start from `endor_davies_nox_crystal.m` and get line positions right
before paying for a grid. For Davies powder spectra set `parameters.raw_signals=true`
and divide the first row returned by `powder` by the second elementwise, so that
orientation-dependent reference signals retain their weight. For Davies ENDOR, set `parameters.e_pwr=pi/parameters.e_dur`
for resonant inversion; the sequence halves the duration for the π/2 readout.

Echo-detected EPR under magic angle spinning is `esr_sol_pulsed/mas_diamond_p1.m`
(P1 centre in diamond, two-pulse echo with a swept carrier, static and 10 to
37 kHz MAS, after Khamrui et al. 2026). The pattern is `singlerot` in
`zeeman-hilb`, which hands the pulse sequence `experiments/echo_sweep.m` a
Hamiltonian rotor stack, one matrix per rotor phase, and nothing else: the
sequence steps through the stack itself from `parameters.rate` (nearest
element at the middle of each fixed time step, phase decreasing with time for
a positive rate as in the Liouville branch, so `rate=0` is the static case,
and only the elements visited are exponentiated),
averages over `parameters.nphases` rotor phases at the start of the sequence,
which stand in for the crystallite azimuth and let a 400-point two-angle grid
suffice, selects the electron coherence pathway with `coherence` instead of a
phase cycle, and sweeps the carrier inside the sequence by adding
`2*pi*offset*Lz` to the stack elements, rebuilding only the pulse propagators
per carrier point because the secular stack commutes with the `Lz` of the
pulsed spin (`parameters.spins`, the electron here); its grumbler refuses a
stack that does not. The sequence takes `pulse_dur`,
`pulse_frq`, `tau`, `echo_win`, `timestep`, `nphases`, `sweep`, and `npoints`
and returns the echo signal integrated over the window (sum times the time
step) and averaged over the start phases, as a column. The rotor rank is set
by the fastest rate and the time step, not by the slowest rate: the stack is
a table of the Hamiltonian against rotor phase and its resolution should match
the time step at the fastest rate, `max_rank` of about `1/(2*abs(rate)*timestep)`,
2700 at 37 kHz with 5 ns steps (a finer stack costs propagators for no gain
beyond the time step, a coarser one loses phase resolution; at slower rates
consecutive steps reuse a stack element); the carrier step must be finer than
the narrowest line (0.5 MHz for the 2 MHz wide central line).

For Liouville MAS EPR, use `echo_sweep` with `singlerot` in `sphten-liouv`
or `zeeman-liouv`. The context supplies the rotor-augmented generator and
relaxation operators; pulses and the interpulse delay propagate directly,
without a Hamiltonian rotor stack or `nphases`. `timestep` samples only the
finite echo detection window. Retain `max_rank` for Fokker-Planck rotor
resolution. Prepare `rho0` with `state()` and the detector with `coil_state()`.
For a complete basis the same spin preparation gives the same absolute signal
in all three density-matrix formalisms, subject to rotor and time discretisation.

## DEER

`esr_sol_pulsed/hard_3_pulse_deer_no.m` is the minimal two-label calculation.
Spinach computes the anisotropic point-dipole tensor from the displacement
in `inter.coordinates`. The example uses no spin-orbit correction. To include
the approximate g-tensor correction, set `sys.enable={'sodd'}` before
`create`. The assumptions string is `'deer'`.

Both `hard_3_pulse_deer_cu.m` and `ridme_cu_nitroxide.m` use this correction
for the Cu(II)–nitroxide pair. The separate analytical DEER estimate uses
the product of the isotropic g values instead.

```matlab
sys.isotopes={'E','E'};
inter.zeeman.eigs{1}=[<gxx> <gyy> <gzz>];  inter.zeeman.euler{1}=[<a> <b> <g>];
inter.zeeman.eigs{2}=[<gxx> <gyy> <gzz>];  inter.zeeman.euler{2}=[<a> <b> <g>];
inter.coordinates={[0.00 0.00 0.00]; [<x> <y> <z>]};   % Angstrom
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);
parameters.rho0=state(spin_system,'Lz','E');
parameters.coil_prob=coil_state(spin_system,{'L-'},{1});
parameters.ex_prob=operator(spin_system,{'Lx'},{1});
parameters.ex_pump=operator(spin_system,{'Lx'},{2});
parameters.stepsize=<time step, s>; parameters.nsteps=<steps>;
parameters.output='brief'; parameters.grid='rep_2ang_3200pts_sph';
deer=powder(spin_system,@deer_3p_hard_deer,parameters,'deer');
```

The observable is `imag(deer.deer_trace)`, and the basis is `zeeman-hilb` with
no approximation. The DEER trace, the RIDME quadratures, and the detailed
DEER excitation FIDs are raw projections, `trace(coil'*rho)`: a spin-1/2
probe at unit concentration gives an echo amplitude of 1/4. Variants:
`hard_3_pulse_deer_gd_1.m` for other label
chemistries, `hard_3_pulse_deer_exchange.m` when exchange coupling matters,
`soft_4_pulse_deer_2e.m` for shaped pulses and orientation selection,
`ridme_cu_nitroxide.m` and `sifter_nitroxide_powder.m` for the
relaxation-induced and single-frequency alternatives.

## DNP

Use one electron and one or more nuclei of a single isotope in `solid_effect`:
both exact and averaged calculations use a single nuclear frequency.

For a microwave-only check of `solid_effect`, use `g=parameters.mw_pwr/4`
and `omega=parameters.nuclear_frq`. With positive `omega` and zero static
term, compare the electron raising coherence shift from `kb_third_order`
with the expansion of `omega-sqrt(omega^2+4*g^2)` for small `g/omega`.
The cubic inverse-frequency correction reduces the leading shift in magnitude.

`dnp_sol/solid_effect_freq_scan_1.m` scans the microwave frequency at one
crystal orientation using the `crystal` context with `@dnp_freq_scan`, an
`IK-0` basis, `parameters.method='lvn-backs'` and
`parameters.needs={'aniso_eq'}`. Irradiation is `parameters.mw_pwr` (rad/s),
`parameters.mw_frq` (rad/s), `parameters.mw_oper` (an `Lx` electron operator)
and `parameters.ez_oper` (`Lz`). Relaxation is the Weizmann model:
`inter.weiz_r1e`, `weiz_r2e`, `weiz_r1n`, `weiz_r2n` in hertz plus the
`weiz_r1d`/`weiz_r2d` dipolar matrices, with `inter.temperature` in kelvin.
Field scans are `solid_effect_field_scan_1.m` and
`cross_effect_field_scan_1.m`; pulsed schemes live in the `top_dnp`,
`xix_dnp` and `novel_dnp` subdirectories. For repeating a piecewise-constant
microwave waveform, use `@dnp_train` in static `powder` with `'esr'`
assumptions. `dnp_sol/plato_profile.m` and `dnp_sol/crw_opt_profile.m`
show build-up at fixed detuning and terminal transfer versus detuning.
Use Cartesian RF amplitudes in rad/s and slice durations in seconds; the
first signal entry is before irradiation.

MAS-DNP has a dedicated non-context driver, `masdnp`, returning the
rotor- and powder-averaged enhancement. For a direct check, sample the
prepared state first, then advance from the first rotor interval and omit
the repeated boundary. See `dnp_mas/solid_effect_mas_powder.m`, with
`*_enlev.m`, `*_dynam.m` and `*_steady.m` companions decomposing the same
physics; these use `inter.equilibrium='dibari'`. Its one-sided thermal
factor can break Hermiticity if the state does not commute with the
lab-frame Hamiltonian (see [thermalisation limits](relaxation.md)).
MAS-DNP diagnostics are quiet by default;
set `parameters.verbose=1` only when debugging. Liquid-phase Overhauser DNP is
`dnp_liq/odnp_liquid_1.m`, running `liquid` with `@dnp_time_dep` and `'esr'`
assumptions; transfer comes from Redfield dipolar cross-relaxation, so geometry
and `inter.tau_c` are the physics, and detection is a row of `Lz` states so
each build-up is tracked separately. For resonant irradiation, set
`parameters.mw_off` to the isotropic electron Zeeman frequency minus the
free-electron frequency in rad/s, not to zero when the two differ.

## PHIP and SABRE

`parahydrogen/pasadena_propanal.m` is high-field PHIP: the hyperpolarised
initial state is two-spin longitudinal order on the former parahydrogen
protons, `state(spin_system,{'Lz','Lz'},{<spin a>,<spin b>})`, and the sequence
is `@hp_acquire` with a small `parameters.pulse_angle` in radians.
`altadena_propanal.m` assumes adiabatic transfer from low field. For its positive
coupling and shift ordering, use the β₁α₄ deviation projector, with negative
two-spin longitudinal order. `sabre_pyridine.m` is the most
instructive file here because it does field cycling explicitly: create at the
polarisation field, start from `singlet(spin_system,<hydride a>,<hydride b>)`,
evolve, disconnect the hydrides with `decouple`, split the Hamiltonian with
`assume(spin_system,'nmr','zeeman')` and `assume(spin_system,'nmr','couplings')`,
then ramp by stepping `Hc+field*Hz` with `step`. Any field-cycling problem can
be built from that pattern.

## Radical pairs, magnetic field effects, CIDNP

`spin_chemistry/singlet_yield_1.m` computes a MARY curve with
`M=liquid(spin_system,@rydmr_exp,parameters,'labframe')`. `sys.magnet` is `1`
for normalisation and the real sweep is `parameters.fields` in tesla, alongside
`parameters.rates` in hertz, `parameters.electrons` and
`parameters.needs={'zeeman_op'}`. `rydmr_exp` gives yield per prepared pair,
not an amount weighted by the host concentration. The basis carries `bas.projections={0}` and
permutation symmetry on equivalent protons via `bas.sym_spins`/`bas.sym_group`,
and ZTE must remain off (do not add `'zte'` to `sys.enable`) because the singlet start state is not
the thermal one. For Haberkorn or Jones-Hore kinetics use `@rydmr` with
explicit `inter.chem.reactions` loss records with named singlet/triplet
selectors (or their `jones-hore-` variants), electron indices, and numeric
rates. Exactly one singlet-selector record defines the initial pair and
yield prefactor in `rydmr`; all records must have empty products for this
full-space resolvent (tracked products use time-domain propagation).
Both yield routines condition on a prepared singlet pair, irrespective of
its initial pool concentration. For absolute amounts propagate a
concentration-weighted state and use unweighted product detectors instead.
A nonzero BiCG flag raises `Spinach:rydmr:solverFailure`; do not interpret
a failed orientation as zero yield. The
exponential and selector routes must not be
mixed. See [relaxation](relaxation.md#chemical-kinetics) for record syntax. Yield anisotropy uses `powder` with
`parameters.sum_up=0`, returning per-orientation yields plus the grid structure
(`singlet_yield_anisotropy_1.m`). CIDNP is a different mechanism, handled
phenomenologically with `magpump` in `cidnp_pumping_2.m`; the explicit geminate
treatment, with reactant and product Liouville spaces stacked by hand, is
`cidnp_geminate.m`.

## Relaxation studies

`relaxation_theory/t1t2_strychnine.m` is the shortest useful file in the
library: build the system with a Redfield superoperator and call
`relaxan(spin_system)` for a printed rate table. No context, no pulse sequence.
To extract one rate by hand:

```matlab
R=relaxation(spin_system);
Lz=coil_state(spin_system,'Lz','<isotope>');
Lp=coil_state(spin_system,'L+','<isotope>');
R1=-(Lz'*R*Lz)/(Lz'*Lz);  R2=-(Lp'*R*Lp)/(Lp'*Lp);
```

Mechanisms one at a time: `dd_relaxation_1.m`, `dd_csa_xcorr_1.m`,
`quad_relaxation_1.m`, `scalar_relaxation_1.m`. TROSY selection is
`trosy_nh.m`. For nuclear `inter.zeeman.eigs`, negate shielding deviations
to obtain chemical shift deviations; the sign sets the CSA–dipolar
interference in the two branches. Measurement experiments are `inv_rec_1.m` and
`cpmg_echo_train.m`; beyond Redfield theory, `sle_solid_limit.m`. Correlation
functions from molecular dynamics are in `relaxation_theory/from_md`.

For `cpmg` with longitudinal initial magnetisation, use an x generator in
`parameters.pulse_op` and a y generator in `parameters.refocus_op` for
Meiboom–Gill refocusing. Omitting the latter selects same-axis Carr–Purcell
pulses. Compare signed echoes, not just their magnitudes.

## Chemical kinetics and exchange

`kinetics/exchange_symmetric.m` is the two-site template. Sites are chemical
substances, and each directed reaction declares its atom matching explicitly.
For two copies of the same isotope:

```matlab
inter.chem.parts={1,2};
inter.chem.concs=[1 1];
inter.chem.reactions={struct('reactants',1,'products',2,...
                            'matching',[1 2],'rate',2e3),...
                      struct('reactants',2,'products',1,...
                            'matching',[2 1],'rate',2e3)};
```

After `create` and `basis`, prepare with `state(spin_system,'L+','1H')` and
detect with `coil_state(spin_system,'L+','1H')`. All `state` methods
are concentration-weighted; no chemistry qualifier is needed. Varying the
rates through coalescence tests an exchange model. `exchange_asymmetric.m`
handles unequal populations, `glucose_exsy_a.m` demonstrates two-dimensional
EXSY, and `relayed_hyperpol.m` relays polarisation through reactions.
`equilibrate(rates,concs)` still solves a separate classical linear network;
its matrix is not an input field for `create`.

For finite continuous-wave saturation, use `liquid` with `@sat_transfer`.
In `kinetics/cest_methyladenosine.m` two carbon reporters share the same
four-state reaction graph, and the signals are referenced to zero duration.
In `kinetics/dest_protofibrils.m` only the free monomer is prepared and
detected; use zero RF at the same duration as the reference. Keep the
rates and measured shifts in the physical model, and the irradiation
offsets, RF strengths, duration, and detector in the experiment.

For spin replacement rather than whole-species conversion, use an additive
`A+B -> A+B` record matching the departing spin to the pool and the pool spin
back to the molecule. `tests/kernel/test_cwdm_flux.m` checks transfer,
departing-spin correlation loss, and invariant concentrations. Do not infer
that a permutation record preserves the old phenomenological flux model's
correlations. Nonlinear examples use `kinetics` and the state-dependent `step`
route; `react_gen` returns product-row maps, not propagation matrices.

Point-to-point magnetisation flux is instead selected with
`inter.relaxation={'flux'}` (or alongside other relaxation theories), using
`inter.flux_rate` and `inter.flux_type`. Supply the usual `inter.rlx_keep`
and `inter.equilibrium` settings. These inputs do not create chemistry
records, and they are inactive unless `'flux'` is selected.

## MRI, imaging, flow and diffusion

`imaging/phase_encoding_2d.m` is the reference; the `imaging` context takes no
assumptions argument. The spatial problem is a box, a voxel count and a
derivative operator; the sample is a set of phantoms Kronecker-multiplied with
spin states and relaxation operators.

```matlab
parameters.ro_grad_amp=<read gradient, T/m>;   parameters.ro_grad_dur=<s>;
parameters.pe_grad_amp=<phase gradient, T/m>;  parameters.pe_grad_dur=<s>;
parameters.t_echo=<echo time, s>; parameters.image_size=[<px> <px>];
parameters.dims=[<x> <y>];        % metres
parameters.npts=[<nx> <ny>];      % voxels
parameters.deriv={'period',3};
[R1,R2]=rlx_t1_t2(spin_system);
parameters.rlx_ph={<R1 phantom>,<R2 phantom>};  parameters.rlx_op={R1,R2};
parameters.rho0_ph={<phantom>}; parameters.rho0_st={state(spin_system,'Lz','1H')};
parameters.coil_ph={<phantom>}; parameters.coil_st={coil_state(spin_system,'L+','1H')};
mri=imaging(spin_system,@phase_enc_2d,parameters);
```

`sys.disable={'pt','krylov'}` is standard here. Variants: `gradient_echo_1d.m`,
`echo_planar_2d.m`, `press_2d_example.m`, `diffusion_weighted_2d.m`.
`nmr_diffusion/diffusion_test_1.m` solves the
diffusion equation with a ghost spin and `sys.magnet=0`, with no spin dynamics
at all; use it to verify a spatial discretisation before adding magnetisation.
`microfluidics/plain_nmr.m` runs the `meshflow` context on an imported
finite-element mesh, coupling flow, diffusion, reaction and NMR. Ultrafast
experiments are `nmr_spen/ufcosy_2spin.m` and `ufdosy_1spin.m`.

For complex samples rather than a reconstructed image, use
`parameters.seq=pulseq_read(filename)` on a Pulseq 1.4.1 text file.
Keep the grid and phantoms, use explicit Liouville matrices, set
`parameters.spins={'1H'}` and `parameters.offset=0`, and use an
`L-` coil instead of the `L+` coil above to detect M+. Supply a positive
`parameters.max_step` in seconds and call
`out=imaging(spin_system,@pulseq_acquire,parameters)`. Compare `out.fid`
at fixed dwell centres (`out.t`, seconds) while decreasing the ramp step.
The reader stores half-nanosecond ticks. It accepts resonant default-raster
or two-point constant RF, trapezoids, delays and a resonant ADC, not
arbitrary gradients, frequency offsets or extensions.

For an analytic check on a stationary 1D sample,
`examples/imaging/field_profile_echo.m` separates the uniform offset phase from
the gradient echo and compares the latter with the discrete voxel sum rather
than the continuous sinc limit.

### Bounded or periodic Cartesian dipolar feedback

Set `parameters.field='isolated'` for an isolated object or
`'periodic'` with an axial demagnetising factor for a repeating pattern.
With `parameters.needs={'ddf'}` the context builds the Fourier multiplier;
the sequence receives the complete Hamiltonian. For a direct field
calculation use `ddf_cartesian` with `ddf_bounded` or `ddf_periodic`.
Voxel order is X fastest, magnetisation in A/m, and field in tesla.
Zero the source outside the sample, not the field. For an impermeable
wall use `parameters.deriv={'faces','reflecting'}`, an occupancy mask, and
`diff` in m²/s. Periodic box faces use `{'faces','periodic'}`. The bore
example returns complex projection data before display.

For a uniform, on-resonance coil and a positive gyromagnetic ratio, radiation
damping adds a spatially uniform field proportional to
`[-mean(My),mean(Mx),0]` in the resonant frame. The coefficient has units
T m/A and includes the filling factor. Add this term to the field callback
only when modelling coil feedback; it is not a dipolar shape correction.
The waveform regression switches this term on separately.

Use `ddf_regularised` for the BlochDDFGalerkin centre-quadrature comparison, not the cell-integrated cavity. The `ddf_sphere_decay` example compares the second radial Neumann mode with the archived sphere traces.

The Barros water example calls `imaging` with `@crazed_echo` for the four finite-pulse transients. For the earliest possible acquisition, set `parameters.echo_times=2*(parameters.grad_dur+parameters.t1)+parameters.pulse_dur` with `parameters.t1>=parameters.grad_dur+parameters.pulse_dur`. For the water/acetone scan, `@maxcrazed` returns the two acquisition dimensions for one delay; the example scans delays, performs the Fourier transforms and compares the peaks to Table I.

## Optimal control

For phase-insensitive gate control, supply a nonempty cell vector of Hilbert-sized unitary matrices in `control.gate_targets` instead of state pairs. Use `rho_drift` for one target per drift or `rho_ens` for one per ensemble member. Rectangle slices and LBFGS or RBFGS are required. The terminal fidelity is the squared normalised trace overlap; `control.fidelity` need not be supplied. Phase and Cartesian wrappers return values and gradients, not gate Hessians.
See `SORDOR/sordor_phase.m` for a phase-only example with an offset-specific target gate.

For the 87Rb probe fit in `kernel_from_87rb`, use 50 samples per XiX half-block at 100 ns spacing. Count edges in samples: delaying the reference by even one sample at each reversal changes the causal FIR fit. The saved `kernel_87rb.mat` contains 40 complex taps with unit DC gain and the sampling interval in seconds.

Use `rotor_rf` for sampled complex RF gains, with `dist_drift` to link each map to its physical drift.
For heteronuclear rotor drifts, give `mas_drifts` ordered numerical frames. On a
uniform grid the drift stack alone suffices; on a non-uniform grid request the
second output and pass it as `control.drift_weights`.
The reduced `Tosner_tmSPICE/tmspice_nca.m` case study combines both interfaces:
it reuses each map sampled at a given starting rotor phase across powder
orientations and reports transfer and receive-weighted delivered RF energy.

For unequal drift quadrature, pass `control.drift_weights` to `optimcon` as a
column in drift order. Use the full catalogue and equal replication per drift.
The same normalised case weights apply to fidelity, derivatives, and averaged
forward trajectories, but not to ordinary waveform penalties. Do not combine drift weights with an `ens_weights` map.

For root-sigmoidal amplifier compression, use `@(w)amp_root(w,sat_lvls,s)` with one saturation level in rad/s and one positive integer sharpness per X,Y pair. Check sharp transitions at the knee: the tangential gain is `2^(-1/s)` and the radial gain is half that, independent of the saturation level.

For measured transmit fields, pass a distortion handle `@(w)rf_gain(w,gain)` with one complex row per X,Y channel pair and one column per waveform node. For a spinning sample, sample the map at the same rotor phases as the drift; apply any receive or sample-density weight to the objective, not to the RF waveform.

For single-pole filtering with `@(w)spf(w,p)`, supply one stable pole per X,Y pair. A zero pole passes that pair unchanged, so it can leave one channel unfiltered while the others ring down.

`optimal_control/state_transfer_pro.m` is the full pattern: build the system,
normalise initial and target states, collect control and offset operators,
assemble the drift, hand a separate `control` structure to `optimcon`, optimise
with `fmaxnewton`. In that example and `features_diss_drift`, spin 2 is
Hα, not an amide proton. Derive its carrier with `ppm2hz` from the same
shift used to build the Hamiltonian so that the offset ensemble stays
centred on Hα.

When transforming a coupled RF Hessian with `polar2cartesian`, pass amplitude-row,
phase-column derivatives as `Drp` and the reverse as `Dpr`. Place `Dxy` in X rows
and Y columns. Check with unequal phases and a cross-sample coupling: symmetry
of the full Hessian alone cannot detect an exchange of the mixed blocks.

For cooperative phase control, the `control.freeze` mask matches the two stacked pulse phase profiles: each pulse freezes only its own rows, in both primary and impurity gradients; the objective is unchanged. An empty mask freezes nothing. `grape_coop` retains the requested primary fidelity and uses real-overlap auxiliary derivatives for its squared-impurity penalty, including with nonunit targets. Zero real auxiliary overlaps and zero impurity gradients are valid engine outputs. `fmaxnewton` checks only the initial assembled gradient on unfrozen coordinates for its four derivative methods, but `grape_coop` provides no Hessian and supports only uniform or drift-weighted `lbfgs` and `rbfgs` optimisation; do not reject individual auxiliary contributions. The initial gradient norm must be at least `1e-6`, regardless of the objective value. Objective-only calls with `max_iter=0` do not apply the initial-gradient check.

```matlab
rho_init=state(spin_system,{'Lz'},{<spin>}); rho_init=rho_init/norm(full(rho_init),2);
rho_targ=state(spin_system,{'Lz'},{<spin>}); rho_targ=rho_targ/norm(full(rho_targ),2);
H=frqoffset(spin_system,hamiltonian(assume(spin_system,'nmr')),parameters);
control.drifts={{H}};
control.operators={<Lx and Ly operators per channel>};
control.off_ops={<Lz operators per channel>};
control.offsets={<offset ranges per channel, Hz>};
control.rho_init={rho_init};  control.rho_targ={rho_targ};
control.pwr_levels=2*pi*linspace(<lower>,<upper>,<n>);   % rad/s
control.pulse_dt=<slice duration, s>*ones(1,<n slices>);
control.penalties={'NS'};  control.p_weights=<weight>;
control.method='lbfgs';    control.max_iter=<iterations>;
spin_system=optimcon(spin_system,control);
pulse=fmaxnewton(spin_system,@grape_xy,guess);
```

For nuclear chemical shifts, use `ppm2hz(shift_ppm-carrier_ppm,sys.magnet,isotope)` in `control.offsets` and `control.off_ops={-Lz}`. The optimiser adds the offset term. Use `-2*pi*offset_hz*Lz` in the free-precession and profile Hamiltonians.

With `control.bsiegert=true()`, use unit transverse controls and mutually orthogonal axes on each carrier. A rotated X/Y pair is valid; two copies of X are not. In `coote_badcop`, the RF values scale the waveforms and `NS` penalises mean squared amplitude without capping the XY peak.

For a soft quadratic target on selected waveform samples, set the corresponding `SNS` lower and upper bounds equal. The curvature persists at the target. With paired Cartesian controls and a zero `SNSA` ceiling, the penalty is equivalent to `NS`, even at zero amplitude.

For terminal squared overlap, supply `control.gamma_groups` as a row of positive integer drift labels (for example, `[3 3]` for two drifts in one group). In contrast, optional `control.drift_weights` is a column (for example, `[1;2]`). Cases interfere only when the label and all non-drift catalogue coordinates match. Grouped objectives support first-derivative methods, not Hessians or trajectory penalties. Cooperative impurity gradients still use linear auxiliary overlaps. Diagnostic plots display individual squared overlaps, not complex amplitudes.

For one-sided `SNS` penalties, set `control.l_bound=-Inf` or `control.u_bound=Inf` on the unconstrained side. For `SNSA`, only the scalar ceiling limits amplitude; `Inf` leaves it unconstrained.

For tied pulse repetitions, initialise the full timing and drift sequence
with `optimcon`, then call `fmaxnewton(spin_system,@grape_repeat,guess)` with
one short Cartesian block. Its column count must divide the full waveform
length. The basis and freeze mask must be empty. The optimiser returns one
block; repeat it to reconstruct the full train. Diagnostic trajectories and
waveform penalties apply to that full train. Hessian restrictions are the
same as for `grape_xy`.

For a minutes-scale HADES demonstration, run `examples/optimal_control/features_hades.m`: it trains a four-slice excitation at one RF level per batch, monitors the offset/RF corners, and reports the returned pulse on the full weighted grid.

For value-only HADES, use the **same** `fmaxnewton(spin_system,@grape_xy,guess)` entry with `control.method='hades'` and, for positive iteration counts, explicit `hades_length`, `hades_sigma`, and `hades_step`. The last two are in optimiser coordinates: e.g. a probe of norm 250 Hz at a single nominal 100 kHz power is `hades_sigma=250/100000`, not 250 and not a per-sample displacement. The paper's 15 iterations per draw are a problem choice, not a default. Omitting the maps gives one full, uniform group distributed across the available workers; group labels select training batches, not workers. A simple offset-batched example uses `control.hades_groups=@(c)c(:,4)` and `control.hades_check=@(c)c(:,4)==centre`. Supply nonuniform quadrature by `control.ens_weights=@(c)powder_weights(c(:,2))` with a **column** of powder weights. Use joint index predicates for phase-locked axes. The maps see the post-budget catalogue; zero weights disable cases. Setup publishes the whole distortion table, whereas each evaluation sends only the rows needed by the active cases. Compare fixed-set monitor lines between iterations and the full-ensemble score at the returned pulse, not scores on different training sets. The optimiser does not project waveforms onto a hard power bound.

GRAPE uses the supplied overlap without normalising either argument. For
unit-norm transfer directions, use the vector 2-norm or the matrix Frobenius
norm. For an absolute signal, prepare with `state` and detect with `coil_state`,
as in `optimal_control/bloch_siegert/yusuke_dec.m`. A target built with `state`
also carries the initial concentration and the Zeeman density scaling; it
vanishes for an initially empty product. Rescaling the overlap changes the
relative weight of waveform penalties and can cross absolute gradient thresholds.
For a mixture with unequal Hilbert dimensions, use `sphten-liouv` for a
spherical-tensor state overlap: ordinary Euclidean normalisation of the
concatenated Zeeman density blocks gives a different metric.

`optimcon` distributes the drift generators over the workers of the pool
that is open when it runs and records that pool's identity; each worker then
evaluates its own block of ensemble cases in `ens_block`. The pool must have
`SpmdEnabled` true (the default), and `ensemble` refuses any other pool, even
one with the same number of workers: keep the same pool object from `optimcon`
through `fmaxnewton` and any later `ensemble` evaluation, and re-run `optimcon`
after deleting or restarting the pool. Inside a `parfor` body on a process-pool
worker there is no pool; call `optimcon` in the loop body, and the ensemble is
then evaluated serially on that worker. `control.freeze` masks input-waveform coordinates after the full distortion,
phase, and power derivative pullback; frozen fidelity-gradient entries and
supported Hessian rows and columns are zero (distortion Hessians remain
unavailable). For `grape_curv`, the mask has exactly the shape of the input
curvilinear waveform, with coordinates in rows and time samples in columns;
it is applied after the user-supplied Jacobian pullback, not to intermediate
Cartesian controls. This also masks the pulled-back penalty gradients.
Sweeping `pwr_levels` and `offsets` makes B1 inhomogeneity and
transmitter misplacement part of the optimisation target rather than something
discovered afterwards. Verify by propagating with `shaped_pulse_xy` and taking
`real(rho_targ'*rho)`. The `features_*.m` files demonstrate one concept each
(amplitude constraints, dissipative drift, time-step optimisation, freezing,
keyholes, multiple targets, phase cycling, wave bases); solid-state control is
`static_powder_control.m` and `mas_powder_control.m`. Nonempty keyhole schedules
with `newton` or `goodwin` are explicitly not implemented in `sphten-liouv`,
`zeeman-liouv`, or `zeeman-wavef`, at setup and direct `grape_liouv` entry.
First-order `lbfgs`/`rbfgs` keyhole methods, empty schedules, and existing
Hilbert-space keyhole Hessians remain available; no algorithm is substituted.
Four-output Hessian requests with nonempty state-vector keyholes are refused
even when the configured optimisation method is `lbfgs` or `rbfgs`.
Analytically designed rather than optimised pulses are propagated in
`shaped_pulses/shaped_pulse_gaussian.m` and its chirp, Q5 and SLR siblings.
Offset-independent adiabaticity inversion pulses (Tannus and Garwood, 1996)
come from `oia_pulse(npts,dur,bwidth,am_fun)`: an envelope handle that maps a
`1 x npts` row of times on `[-1,1]` to a finite floating-point row that is
non-negative and strictly positive at interior samples (zeros allowed only
at the two ends) in, Eq. 6 frequency sweep out, same output format and
adiabaticity calibration as `chirp_pulse`; the Table 1 envelopes are one-line
handles in its header and `shaped_pulses/shaped_pulse_oia.m` reproduces
Figure 1 of the paper.
In `zeeman-hilb`, the third output of `shaped_pulse_xy` is the one-sided
ordered propagator for every method: reuse it as `P*rho*P'`, not `P*rho`;
requesting it leaves the chosen two-sided state-propagation method unchanged.
The registered `kernel/hilb_pulse_prop` regression covers all six choices,
including dimension-512 sparse/full CPU controls and GPU checks that explicitly
skip when no usable GPU is present. All six dense GPU methods are tested; sparse
GPU methods requiring scalar division are skipped only when a direct MATLAB
capability probe finds that operation unavailable. Such a skip is not a pass.

When comparing a recorded pulse with its ideal control in `pulse_heterodyne`, use the scope clock for the measured traces. After delay-compensated resampling by 1/20,000, the last output sample need not coincide with the end of the recording.

Optimal control of a quadrupolar nucleus under MAS in Hilbert space is the
`case_studies/Smelko_ChemRxiv_2026` folder (27Al 3QMAS and 5QMAS excitation,
conversion, and central-transition selective pulses). `mas_drifts.m` builds
the rotor-phase-resolved drift Hamiltonians: a `zeeman-hilb` system with
`labframe` assumptions, `hamiltonian` and `carrier`, all three Euler angles
of a two-angle grid (the azimuth sits in `gammas`; this drift builder requires uniform
weights, such as the `rep_2ang_*` grids, and does not return quadrature weights), the rotor rotation in the first
angle, and `rotframe` to second order at every rotor phase tick; each
ensemble member is one grid orientation at one initial rotor phase and goes
into `control.drifts` as a cell array with one Hamiltonian per pulse slice, so
the drifts are time-dependent and the ensemble is grid points times rotor
phases. Sparse orientation or phase sampling overfits (a 100 x 20 ensemble
scored 0.52 on itself and 0.29 on 400 x 32), so optimise at the sampling
density you evaluate at. Targets are density matrix elements: the Hermitian
±MQ coherence combination for excitation, the central-transition population
difference for conversion, the central-transition coherence for the soft
pulse. `mqmas_efficiency.m` propagates the whole z-filtered sequence with
`step` and `coherence` filters and compares hard pulses, sliced at the drift
tick interval, with the optimal control waveforms. The 16000-member drift
ensemble needs the per-worker slicing in `optimcon`; set the pool size with
`sys.parallel={'processes',N}` in `sys` and never open a pool before
`create`, which destroys foreign pools.

## Fitting to experimental data

`fitting/fumarate_global.m` is the template. A driver loads and normalises the
data, sets a guess and `optimset` options, and calls `fminsearch` with a
closure; a local error function unpacks the parameter vector, rebuilds the spin
system from scratch, simulates, resamples onto the experimental axis, and
returns a scalar residual.

```matlab
function err=errfun(axis_expt,spec_expt,params)
sys.output='hush'; sys.disable={'hygiene'};       % mandatory inside the loop
... absorb params, build sys/inter/bas, create, basis, simulate, apodise, FT ...
axis_theo=sweep2ticks(parameters.offset,parameters.sweep,parameters.zerofill);
spec_theo=interp1(axis_theo,spec_theo,axis_expt,'pchip');
err=norm(spec_expt-spec_theo)^2;
```

Four things make this work. `sys.output='hush'` and `sys.disable={'hygiene'}`
stop Spinach flooding the console and repeating consistency checks on every
function evaluation. The fumarate fit varies linewidth and amplitude for
each nucleus. For a single substance of Hilbert dimension d, replacing a
Zeeman initial state X by X/d divides the FID by d in a linear acquisition.
Multiply only the initial receiver gains by d to preserve the starting
spectrum; leave the coil and physical parameters alone.
The `interp1(...,'pchip')` resampling onto the experimental axis is what
makes a pointwise residual meaningful. Relative weighting between datasets
comes from the pre-fit normalisation constants and nothing else; there is no
regularisation anywhere in the shipped examples. Variants worth copying:
disjoint spectral windows concatenated into one residual and integral-normalised
to their proton counts (`fitting/fluoroalkanes/syn_difluorobutane.m`);
coupling offsets from literature values in `fitting/nmr_kinetics/glucose_exsy_b.m`.
The glucose EXSY fit uses linear exchange rates (parameters 1, 2, 15, and 16)
and log10 rotational correlation times in seconds (17 and 18). It sets
`'UseParallel'`, guards the live plot with `if ~isworkernode`, and limits
`fminsearch` to ten iterations for demonstration.

Two fits need no optimiser. `fitting/nmr_rdc/saupe_example.m` reads coordinates
with `read_pdb_pro`, matches them to measured couplings, and gets the Saupe
order matrix from `S=rdc_fit(isotopes,xyz,rdc_hz)` by pseudoinverse least
squares, with `xyz2rdc` back-calculating for the correlation plot.
`karplus_curves/leu_chi_fit.m` calls
`[A,B,C,sA,sB,sC]=karplus_fit('<log directory>',{[<i> <j> <k> <l>]})` over a DFT
dihedral scan, where the four indices define the dihedral and the coupling is
read between atoms one and four; the returned curve is
`A*cosd(phi).^2+B*cosd(phi)+C`.

## Singlet states

`singlet_states/m2s_example.m` converts magnetisation to singlet order with no
context: the Hamiltonian is built with `hamiltonian(assume(spin_system,'nmr'))`,
`Lx` and `Ly` operators are passed to the kernel function
`m2s(spin_system,H,Cx,Cy,rho0,<J coupling, Hz>,<Zeeman frequency difference,
Hz>)`. The signed singlet population deviation is read off by projecting
the evolved traceless state onto
`singlet(spin_system,<spin a>,<spin b>)/4` in this unit-concentration
`sphten-liouv` example. The division converts the prepared density to the
bare detection projector. For `s2m_example.m` the initial singlet already
carries the full host concentration; do not divide it by four. Both
functions accept either sign of the coupling and of the frequency difference:
the echo-train repetition count uses their magnitudes and the phase of the
90-degree pulse next to the lone tau delay follows the sign of J.
Lifetimes limited by intramolecular mechanisms are in the `decoherence_*.m`
files; `singlet_imaging_1.m` combines singlet order with the imaging context.

## Zero-field and low-field NMR

`nmr_zerofield/zero_field_methanol.m` sets `sys.magnet=0`, uses `'labframe'`
assumptions, and calls `@zerofield` through the `liquid` context. Chemical
shifts are irrelevant at zero field, so the spectrum is determined entirely by
J-couplings and magnetogyric ratios; permutation symmetry on equivalent groups
is the main cost saving. `parameters.detection='uniaxial'` and
`parameters.flip_angle` describe the readout, and subtracting `mean(fid)`
before apodisation removes the DC component. Related: `zero_field_benzene.m`,
`small_field_acetonitrile.m`, `field_drop_acetonitrile.m`.

## Paramagnetic NMR and partial alignment

Use `solid_harmon(l,m,xyz)` for regular solid harmonics on Cartesian
displacements. In `points2mult` a source at the metal contributes only to
the monopole. Do not pass the origin to `xyz2sph` or place an observation
point at the metal in the inverse-power models `ppcs` and `lpcs`.

For a distributed electron density, pass the coordinates of the first and
last samples in Å to `kpcs`, not the periodic box lengths. When padding,
extend each limit by the number of added samples on that side times the
original spacing, as in `nmr_paramag/point_vs_distr.m`.

`nmr_paramag/simple_pcs_1.m` introduces a point susceptibility centre through
`inter.suscept.chi` (a 3x3 tensor) and `inter.suscept.xyz` (its position in
Angstrom), giving both a pseudocontact shift and Curie relaxation.
`inter.rlx_keep='labframe'` matters here: the Curie mechanism is not secular in
the usual sense and is lost under a tighter truncation. `point_vs_distr.m`
compares the point-dipole approximation against a distributed susceptibility,
`dft_density.m` uses DFT spin densities, and lanthanide-binding case studies
are in `nmr_paramag/calbindin`.
The inverse PCS fit in `tm_1igv_distr_fit.m` can keep other arrays resident
on the GPU across calls to `ipcs`; budget device memory for those arrays
as well as the reconstruction grid.

Partial alignment is a separate mechanism. `liquid_crystals/rdc_twospin.m`
supplies `inter.order_matrix` (a dimensionless 3x3 Saupe matrix) alongside
`inter.coordinates`, and requests the RDC machinery with
`parameters.needs={'rdc'}` before calling `@clip_hsqc`. The couplings follow
from geometry and order matrix; do not also add them by hand.

## Giant spin, lanthanides and molecular magnets

Hilbert-space problems with large multiplicities. `E<N>` declares an electron
of multiplicity `N`, so `E4` is S=3/2, `E8` is S=7/2, `E13` is J=6 and `E16` is
J=15/2. The field-scan drivers are called directly, without a context, and
`sys.magnet` must be `1` whenever a driver or a sequence sweeps the field. The
exception is `giant_spin/case_studies`, where the pulsed-field magnetometry
scripts run `pulsed_field` through `crystal` and `powder` with the `labframe`
assumption set, `parameters.needs={'zeeman_op'}`, and `parameters.sum_up=false`
under `powder`. Those scripts take spin operators from the spin system
(`operator(spin_system,'Lz','E17')`, never `stevens` matrices, whose basis
ordering is an assumption) and draw the equilibrium magnetisation at a field
other than `sys.magnet` from the kernel: build `H=H0+B*Z` with `H0` the
labframe Hamiltonian minus the unit-field Zeeman operator and `Z` from
`hamiltonian(assume(spin_system,'labframe','zeeman'))`, then
`rho=equilibrium(spin_system,H)` and `real(hdot(coil,rho))`, rather than
re-deriving Boltzmann populations from `eig`. In `dimer_exchange_types.m`, set
unit spin-phonon amplitudes between adjacent projections in the coupled
singlet–triplet basis and transform back to the product basis for `crystal`;
a product-basis mask would decouple the singlet. The case studies reproduce the
figures of arXiv:2609.16352 with that paper's axis limits, colours, and state
counts: the Mn trimer scripts run in the paper's 16-state and 26-state
effective bases from `mn3_trimer_basis.m` (common eigenstates of the isotropic
exchange, total S², and total S_z, lowest per S_z or all within 25 cm^-1), which
`mn3_trimer_magn.m` feeds to `pulsed_field` directly with the projected
Hamiltonian, `parameters.hzeeman`, and observable after
`assume(spin_system,'labframe')`, a legitimate way to run a field-sweep
sequence in a reduced basis without a context. Keep the helper's highest-weight
phase convention when assigning unit couplings between adjacent projections:
rephasing the basis requires transforming the phonon operator too.
Zero-field splitting via D and
E (`quartet_levels.m`):

```matlab
sys.magnet=1.0;                        % 1 T required by fieldscan_enlev and fieldscan_magn
inter.zeeman.matrix={<3x3 g-tensor>};
inter.coupling.matrix{1,1}=zfs2mat(<D, Hz>,<E, Hz>,<a>,<b>,<g>);
parameters.fields=[<lower> <upper>];   % tesla
parameters.orientation=[<a> <b> <g>];  % radians
parameters.nstates=<levels to track>;
fieldscan_enlev(spin_system,parameters);
```

For Gd-DOTA hole burning, `esr_sol_pulsed/holeburn_gd_dota_powder.m`
uses `zfs_sampling(30,5,0)` for both spectra. The cutoff applies to each
ZFS weight, not their cumulative sum. Before pruning, check the discarded
mass and compare both spectra against the unpruned grid.

Higher-rank crystal fields go in through `inter.giant.coeff`, a per-spin cell
of rank-indexed vectors of length `2k+1` in hertz, with `inter.giant.euler`
giving a rotation per rank. Stevens parameters from a ligand-field calculation
are converted with `icm2hz` then `stev2sph` and rotated with `wigner`
(`dy_lft_single_1.m`). Drivers: `fieldscan_enlev` for Zeeman diagrams,
`fieldscan_magn` for finite-speed sweep magnetisation and hysteresis
(moment per molecule, mole-fraction average for mixtures), `eqmag` for
single-substance equilibrium molar magnetisation (independent of concentration,
even at infinite dilution; mixture molar normalisation is not supported;
`create` and `basis` must be re-run inside the loop when field or temperature
changes), `fieldsweep` for powder EPR
(`lanthanide_powder.m`), `geffect` for the effective g-tensor of a Kramers
doublet. Relaxation work needs `sphten-liouv`: `lanthanide_redfield.m` for
electron T1 and T2 against the axial ZFS parameter, `nuclear_relaxation_1.m`
for nuclear relaxation near a fast-relaxing ion by adiabatic elimination with
`adelim`. Multi-centre clusters use `sys.enable={'sodd'}` for spin-orbit
corrections to the dipolar couplings; exchange couplings enter
`inter.coupling.scalar` in hertz in the NMR convention.

## Tensor visualisation, quantum technology, fundamentals

Interaction tensors are rendered straight from the parser output, without
`g2spinach`: `props=gparse('<file>.log')` (or `oparse`, `c2spinach`), then
`cst_display(props,{'<element>'},<scaling factor>,[],options)` with
`options.style` set to `'ellipsoids'` or `'harmonics'`. `efg_display` and
`hfc_display` take the same arguments, and the empty fourth argument requests
automatic bonding at a 1.6 Angstrom cutoff. The scaling factor is a display
convenience with no physical meaning, and differs by orders of magnitude
between tensor types because their eigenvalues do. Examples: `cst_strychnine.m`, `efg_silicate.m`, `hfc_pyrene.m`.

For phosphorus defects in diamond, use `[sys,inter]=diamond_p(parameters)`
with `parameters.orientation` set to `'111'`, `'110'`, or `'100'`. Set
`parameters.centre` to `'np8'` for one 31P nucleus or `'np9'` for two
inequivalent 31P nuclei, ordered by decreasing hyperfine strength.

`quantum_tech/jaynes_cummings_a.m` couples a spin to a cavity mode with a
finite photon-number ladder. A full product of level projectors describes a
pure state, but `state` gives it only the weight of that level in the uniform
ensemble. For a single occupied substance at unit concentration, see how
`quantum_tech/jaynes_cummings_b.m` divides the preparation by its initial
`chem_concs` value and uses `coil_state` for absolute detection. In Zeeman
Hilbert space, `operator` gives the unweighted projector directly.
If `inter.modes.carriers` is set, `inter.modes.frqs` gives detunings in Hz.
The `cavity` Hamiltonian keeps them; `labframe` and `spin-phonon` restore the
carrier for each mode. Thus `device` with `parameters.needs={'rho_eq'}`
prepares the laboratory Gibbs state even for a rotating-frame sequence.
The directory also covers Tavis-Cummings, Purcell
decay, vacuum Rabi splitting, transmons, STIRAP and NV centres
(`quantum_tech/diamond_defects`). `fundamentals` is where to look when a method
rather than an experiment is in question: `strong_coupling.m` and
`roof_effect.m` for second-order spectra, `state_spaces_1.m` for
correlation-order dynamics and the bypass route that assembles `L=H+1i*R` by
hand instead of using a context. Keep all coherence orders in that IK-1 basis
until Redfield integration is complete: dipolar terms couple +1 to other orders
and back. See the symmetry and state-space restriction
files for basis-truncation behaviour. `extremes/high_symmetry_1.m` needs tens
of cores and over a hundred gigabytes; `nmr_stochastic/snmr_strychnine.m`
requires a GPU.

## Periodic high-frequency effective generators

For a finite Fourier series `H(t)=sum H_n*exp(1i*n*omega*t)`, use
`[F,K]=floquet_magnus(H,omega,order,t0,theory)`. Supply an odd-length
row cell array ordered from negative to positive harmonic, angular frequency
in rad/s, effective inverse-frequency power zero to three, an initial time
in seconds, and either `'van_vleck'` or `'aht'`. The former fixes a zero-mean
kick; the latter fixes a kick that vanishes at the specified initial time.
The order number counts inverse-frequency powers: the paper's fourth-order
effective Hamiltonian is `order=3` here.

The mathematical factorisation is
$U(t,t_0)=e^{-iK(t)}e^{-iF(t-t_0)}e^{iK(t_0)}$, but examples should delegate
its execution to Spinach: prepare states with `state`, detectors with
`coil_state`, apply dimensionless kicks with `step`, propagate the effective
generator with `evolution`, and read observables with `hdot` or native
observable evolution. Use `operator` or `pauli` rather than literal spin
matrices. A time-dependent reference can use the existing three-point
`step` quadrature; check its time-grid refinement rather than writing a
separate Schrodinger ODE or matrix-exponential density propagation. The
returned kick includes one extra inverse-frequency power for intra-cycle sampling.
Do not judge accuracy from quasienergies alone: omitted kicks can preserve
eigenvalues while corrupting complex signals. Check direct time propagation,
Fourier resolution, expansion order, and the intended observation interval.

Keep native `floquet` and `singlerot` contexts for full-space MAS dynamics.
`drifts(spin_system,@singlerot,parameters,assumptions)` extracts their
Fokker-Planck generators for reference propagation, but those generators
include the spatial derivative and are not the temporal Fourier input to
`floquet_magnus`. Obtain physical phase Hamiltonians using `rotor_stack`
and Fourier transform that stack instead. The integration test
`test_fme_context` checks this input against native FP phase blocks and
propagation; its signed phase convention uses
`omega=-2*pi*parameters.rate`. This is not a harmonic extractor for
nonuniform grids, diffusion, or arbitrary flow.

## Exporting NMR and EPR data

For native Spinach outputs, prefer `jcamp_nmr(spin_system,parameters,signal,domains,info)`
for 1D/2D/3D NMR arrays and named quadrature structures, or
`jcamp_epr(spin_system,parameters,signal,kind,info)` for electron acquisitions,
processed spectra, returned field sweeps, and ENDOR RF scans. NMR domains are
in physical F1/F2/F3 order; 2D arrays are [F2,F1], while 3D arrays are [F1,F2,F3].
No phase cycling or quadrature recombination is performed. Frequency axes use
`ft_axis` in Hz; NMR observation frequencies come from nuclei and the field.
For non-uniform EMR times or custom maps, use `jcamp_signal` with explicit
axis columns in MATLAB array order. See the [wrapper examples](../../../jcamp/README.md#export-directly-from-spinach-results)
for required ownership and method metadata, units, and native row scan shapes.

Use `text=jcamp_export(data)` in `interfaces/jcamp/` for JCAMP-DX export.
Its [documented structure](../../../jcamp/README.md) supplies ownership, typed
blocks, metadata, and either explicit traces, general NTUPLES pages, or peaks.
Complex traces retain separate real/imaginary channels; multidimensional and
hypercomplex data require explicit page coordinates and component names.
Multiple datasets become a LINK file. Set `data.filename` to also write the
returned text. No FFT, referencing, normalisation, unit conversion, or
integer quantisation is performed. NMR observation frequency is in MHz; EMR
microwave frequency is in Hz. The caller supplies the experiment-specific
metadata, including pulse sequences and quadrature conventions. Tabulated
abscissa units must match the declared NMR/EMR type; NMR delay text must
contain the finite real numeric pair `(RD, ID)`. Multiplicity applies only to NMR
peaks. Axis units and core EMR methods are validated; NMR 5.01 permits
`MAGNITUDE` and `POWER` alongside `ARBITRARY UNITS`, without applying a
transform. Add a PAGE variable when replicate identity must be explicit to
coordinate-keyed readers.

Supply `.SIMULATION SOURCE` and `.SIMULATION PARAMETERS` as non-empty ASCII
text (row strings or cell vectors of lines), not numeric arrays.

Complex NMR quadratures use `ARBITRARY UNITS`; magnitude/power data must
be real and already transformed. NMR assignments may omit heights and method
comments; widths require a method description.

## Snapshot POD for repeated parameter families

For an explicitly covered system and parameter family, train with `pod_basis`,
project fixed affine terms and state/detection columns using `pod_project`, then
supply coefficients and a uniform grid to `pod_evolve`. Keep Euclidean ordering
and Liouvillian convention L=H+1i*R+1i*K, rad/s; time is seconds. Integer inputs
and counts are double. No metric, processing, reference subtraction, stability
repair or positivity constraint is inferred.

Weighted snapshot matrices or covariance-equivalent factors are normalised in
one binary frame before SVD, QR, rank decisions and residual measurement.
Exact SVD is the full-data reference. Randomised SVD applies weighted blocks in
bounded slices, reorthogonalises after every data/adjoint pass and factors only
compressed snapshots, following Halko et al., DOI:10.1137/090771806. Preserve
caller RNG; exclude validated zero-weight blocks from workspace but retain
original-dimension rank thresholds and diagnostic padding. Form retained modes
only and release Gaussian coefficients before compressed data.

Physical diagnostic energy may round to zero or infinity. Use relative residuals
and the returned scaled diagnostics, not squared energy, for numerical decisions.
Normalisation that loses nonzero components is unsupported. Factor truncation
qualifies reconstruction of supplied factors, not omitted original trajectories.
POD snapshot optimality is not a reduced-output error guarantee; see Benner et al.,
DOI:10.1137/130932715. Validate held-out complex FIDs and identically processed
spectra against full Spinach; report offline costs separately from repeated queries.

Projection normalises data before matrix products and restores physical units.
Evaluation assembles the time-scaled affine sum in one binary-exponent frame,
then restores only the summed generator. Normalised propagation carries real
scalar growth and state amplitude separately, restoring only the Hermitian
observable. Use MATLAB's maintained reduced exponential; do not introduce a
heuristic size dispatcher. Unsupported component ranges, unrepresentable
projected coordinates/generators and nonfinite final signals remain explicit errors.

Initial-only and exact constant signals avoid an unnecessary exponential after
validation. Common structural stationarity must use the same side across every
active term; mixed state/detector sides do not establish stationarity. Computed
zero actions can underflow and are not certificates. Sparse storage is preserved
through native exponential actions. Blocks are bounded by reduced rank and a
Hermitian-part growth estimate; exactly diagonal models use componentwise exponentials. The
forward/adjoint choice preserves the Hermitian signal and native norm estimates
preserve caller RNG. No componentwise
accuracy or arbitrary-precision guarantee is implied for ill-conditioned models.

The observable is accumulated with component exponents, and propagation removes coordinates outside structural state-to-detector paths. Implicit term-support traversal avoids constructing dense support graphs. Per-term assembly workspaces are released before physical rescaling. The diagonal is separated once; scalar shifts are applied in the callback without a second dense generator. Hermitian radii and forward/adjoint norms use sparse reductions or bounded dense column/row scans. Real states/actions retain real storage. Fixed off-diagonal bounds are measured once; shifted diagonal bounds are cached per block. Dense range scans use bounded columns. Fixed basis adjoints and component ranges are prepared once outside projection slices. All-real projection data retain real working slices and prepared coordinates. Extreme normalised operand ranges are explicit errors, not silent product underflow.

Repeat directed reachability on the assembled affine sum before restoring
physical units, because affine cancellation can disconnect previously linked modes.
Sparse POD action bounds use absolute row/column sums, with their half-sum
bounding Hermitian radii without constructing a Hermitian part. Rayleigh
estimates stream normalised columns and sparse scalar overlaps. Binary
scaling checks stored component counts, avoiding implicit-zero masks.

Accumulate affine entries with TwoSum-based compensated additions
(Ogita et al., DOI:10.1137/030601818, Algorithms3.1/4.1). Compensation
workspace is column-sized. Dense outputs are preallocated; sparse output
columns are staged and concatenated once to avoid quadratic sparse-pointer
insertion. Reject a final zero whose correction accumulation lost information
before using it as structural evidence. These transforms apply to computed
scaled terms, not exact coefficient products or arbitrary-precision sums.

Physical projection restoration must retain every nonzero working component.
Reject real or imaginary components rounded to zero before storing terms or
states; representable subnormal coordinates remain supported.

POD evaluation recognises an exactly diagonal assembled generator and applies its componentwise closed-form exponential one state column at a time. This avoids retaining a dense zero off-diagonal matrix and bypasses the generic non-diagonal action-norm restriction; existing numeric range and finite-observable contracts still apply.

Exactly diagonal POD modes carry individual binary state amplitudes. Evaluation forms bounded exponential residuals and phases rather than a potentially overflowing/underflowing standalone exponential; observable accumulation combines each coordinate exponent with its Hermitian detector product. Exact-integer exponent limits and finite-output requirements remain explicit.

POD observable accumulation accepts discarded working products only if an absolute power-of-two bound on their complete computed physical tail lies below half the smallest subnormal. This supports fully damped modes alongside surviving signals without discarding a potentially representable collective tail.

Diagonal POD updates require the cached factor and changing state component bounds to give a normal nonzero double product. Subnormal working products are rejected explicitly before phase loss or quantisation; the conservative restriction can reject a finite physical observable, while the normal-product boundary remains supported.

POD observable exponent alignment checks exact binary scale restoration, including nonzero subnormal quantisation. Inexact aligned groups require the existing complete physical-tail bound before they may be discarded; representable tails are explicit errors. Exactly aligned subnormal groups remain supported through cancellation. Regression controls use independently known residuals with real/imaginary signs, exchanged state/detector roles and dense/sparse terms.

Observable group addition reuses the TwoSum transform and cascaded correction to retain aligned cancellation residuals; a computed zero with lost correction information is rejected. This is compensation for computed products, not arbitrary-precision or exact-product summation.

Computed component products sharing an exponent are accumulated with TwoSum and cascaded correction before zero groups are filtered. A zero group with lost correction information is rejected. The aligned-group stage retains its own compensation; neither stage certifies exact real-number products. Signed real/imaginary, exchanged state/detector, reordered and dense/sparse controls retain a dyadic residual of one.

Normalised Galerkin column-slice sums retain TwoSum/cascaded corrections in projected-output-shaped workspace before physical restoration. A zero coordinate with lost correction information is rejected, rather than certifying a stationary generator. Compensation applies to computed slice products, not exact matrix multiplication. Independent dense/sparse and real/imaginary dyadic controls retain a projected 2^-56 term and its finite long-time phase.

## Radiation damping and shared-coil feedback

Use `examples/nmr_liquids/radiation_damping/` for nonlinear probe feedback:

- `rd_closed_form` checks single-spin recovery against the tanh/sech solution.
- `rd_detuned_probe` demonstrates probe-phase-dependent damping and pulling.
- `rd_inhomogeneous` treats a Gaussian isochromat ensemble in one shared coil.
- `rd_coupled_pair` compares quantum AX/AB dynamics with spectral-line models.
- `rd_coupled_spectrum` compares coupled-proton spectra with and without feedback.

The examples use a state-dependent generator with `iserstep` and `LG4`.
For isochromats, sum the weighted transverse magnetisation before constructing
the feedback field, then apply that same field to every isochromat. Do not
propagate separate feedback fields and average the results. Choose the grid
range from the line-shape tails and its spacing from the acquisition duration:
the recurrence time is the inverse spacing in Hz and must lie well beyond the
acquisition. Check convergence under refinement, not just agreement with a port
using the same grid. For integrator comparisons, retain
`examples/fundamentals/quadratures/product_quadratures_2.m` as the companion
example; it compares numerical methods rather than providing an analytic truth.
