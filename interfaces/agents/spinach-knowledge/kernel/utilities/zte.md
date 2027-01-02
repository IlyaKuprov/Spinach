# kernel/utilities/zte.m

- Signature: `projector=zte(spin_system,L,rho,nstates)`

## Purpose

Zero track elimination inspects the first few trajectory steps and removes coordinates whose amplitudes remain below a user-specified tolerance.

## Physical / mathematical content

Screening follows the actual initial state under the supplied Liouvillian. For a horizontal stack, the retained space contains the union of populated coordinates, without mixing the phases of different columns. This is trajectory-level pruning, not a change of spin basis or an orthogonalised Arnoldi/Lanczos construction.

## Numerical / algorithmic content

State columns are propagated together in bounded batches, one `step` call per batch and time point; a batch is discarded after its sampled trajectory has contributed to the row maxima. The batch width limits the complex-double dense input to approximately 16 MiB (except when a single column exceeds that bound). Each column is normalised before the shared Taylor propagation and restored afterward, so a weak column is not lost to the convergence tolerance set by a stronger one. Row-wise maxima of absolute amplitudes across the stack and sampled times determine the retained coordinates; exactly zero columns contribute no support.

Sampling uses `1/cheap_norm(L)` (unit time for a zero generator), up to `zte_nsteps` samples including the initial state. A logical mask records which coordinate–column pairs have exceeded the tolerance. Its nonzero count stops growing exactly when no column gains support; counting occupied rows alone can miss growth within their union. Without `nstates`, coordinates whose maxima are strictly below `zte_tol` are dropped. With `nstates`, the largest row maxima over columns and sampled times determine the retained coordinates.

The existing not-enabled, occupied-row-density, and small-matrix-1-norm shortcuts take precedence over propagation and over `nstates`; they return scalar `1`, leaving the basis unchanged. The count is validated against the number of rows, not the number of input columns.

In the compiled spherical-tensor space, every substance unit coordinate survives screening, including zero-population and spin-free blocks. These mandatory coordinates may increase the retained dimension beyond `nstates`. For symmetry-reduced calls, `reduce` supplies the projected unit support rather than original block offsets.

## Syntax

```matlab
projector=zte(spin_system,L,rho,nstates)
```

## Parameters / inputs

- `spin_system`: Spinach system in `zeeman-liouv` or `sphten-liouv` formalism, supplying tolerances and algorithm switches.
- `L`: square Liouvillian used for time propagation.
- `rho`: initial state column or horizontal stack of state columns, with the same number of rows as `L`.
- `nstates`: existing optional positive integer, no larger than the state-space dimension. When screening runs, keeps this number of the most populated coordinates irrespective of the amplitude tolerance.

## Outputs

`projector` projects into the reduced space. Use `L_reduced=P'*L*P` and `rho_reduced=P'*rho`. A scalar `1` signals an unchanged basis.

## Header notes

Set `sys.tols.zte_tol` before `create` to change the default tolerance. The effective threshold in Zeeman Liouville space is this setting divided by the largest substance Hilbert dimension, to account for the reciprocal dimension in the density. This changes screening, not the amplitudes used for explicit ranking. ZTE is opt-in: add `'zte'` to `sys.enable`. With tiny interactions or nearly equivalent spins, leave it off.

Method reference: [Kuprov, JMR (2008), doi:10.1016/j.jmr.2008.08.008](https://doi.org/10.1016/j.jmr.2008.08.008). See also [the function Wiki page](https://spindynamics.org/wiki/index.php?title=zte.m).

GPU screening uses full, bounded batches of state columns for relational comparisons, not a dense Liouvillian. The coordinate maxima return to the host for projector construction.
