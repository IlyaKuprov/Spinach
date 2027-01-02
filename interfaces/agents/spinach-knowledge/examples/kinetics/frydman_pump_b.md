# examples/kinetics/frydman_pump_b.m

- Signature: `frydman_pump_b()`

## Purpose

This is the source's Figure 9 water-exchange spin-lock pump example, attributed to Lucio Frydman. The source cites [the JMR article](https://doi.org/10.1016/j.jmr.2021.107083) and estimates a calculation time of seconds. It simulates a sequence and plots trajectories; it does not itself report a fitted exchange rate or a numerical endpoint.

## Spin and exchange model

The model has four peptide spins in the order H, N, C-alpha, and carbonyl C, plus 100 water protons. It sets `sys.magnet=11.7` (the source gives no unit beside this field parameter), all water-proton shifts to zero, and the listed H-N and N-carbonyl-C scalar couplings to -45 and 8. The source does not annotate units for these coupling entries. It assigns both T1 and T2 values in seconds: H 0.2722, N 0.8, C-alpha 2, carbonyl C 2, and water 0.2994. Relaxation is selected as `inter.relaxation={'t1_t2','flux'}`. Diagonal retention and `IME` equilibrium apply to the T1/T2 contribution, while flux is added separately; temperature is 298.

The amide proton (spin 1) and first water proton (spin 5) exchange at 1000 in each direction; each distinct water pair exchanges at 1e4. These are source-assigned rates, not measured values.

## Sequence and propagation

The function uses the `sphten-liouv` formalism with `IK-1`, scalar-coupling connectivity, `inter_level=4`, and `prox_level=1`. It starts from isotropic thermal equilibrium and executes ten loops. Each loop applies the source-described flip-lock-backflip-lock-backflip pump: the sequence performs forward 90-degree flips, propagates through two cross-polarisation periods, applies the listed proton, carbon, and nitrogen back-flips, then destroys residual coherences with `homospoil`. The two effective DIPSI Hamiltonians are built with different Zeeman and coupling settings for the two periods.

Each loop samples the 11 ms and 53 ms contacts in 11 and 53 steps respectively. The trajectory omits each contact’s initial state and retains its endpoint, which feeds the next pulse. The first two contacts end at 11 and 64 ms. Flips and crushers add no contact time.

## Observable and scope

The trajectory is projected onto H, N, and carbonyl-C longitudinal and transverse operators (`Lz` and `Lx`). Three stacked plots show the paired Z/X expectation-value traces against cumulative contact time, from 1 to 640 ms in 1 ms steps.

This is a forward sequence simulation with source-specified relaxation and exchange inputs. The page does not infer a fitted rate or quote a trajectory value not printed by the source. See the [MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/examples/kinetics/frydman_pump_b.m) for the complete setup and pulse implementation.

## Exchange during propagation

The peptide and water spins belong to one substance at unit concentration. The sequence receives intermolecular flux in `R`, specified by `inter.flux_rate` and `inter.flux_type`. There are no reaction records or frozen reaction generators. Adding replacement reactions for the same transfers would count exchange twice.
