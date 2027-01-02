# examples/fundamentals/state_spaces_2.m

- Signature: `state_spaces_2()`
- Source: [`examples/fundamentals/state_spaces_2.m`](https://github.com/IlyaKuprov/Spinach/blob/main/examples/fundamentals/state_spaces_2.m)

## Model and question

This pulse-acquire proton NMR example displays the density-operator content by spin-correlation order for anti-3,5-difluoroheptane. It concerns correlation-order state-space representation, not an angular or powder-quadrature test. The source comment calls the molecule a 16-spin example; the isotope array has 23 sites: seven spin-zero `12C`, fourteen `1H`, and two `19F`, so the listed spin-bearing nuclei number 16.

The field is 11.7464 T. Chemical shifts and scalar couplings are specified explicitly in the source. The two `19F` shifts at sites 10 and 18 are set to zero, with source comments giving -184.1865 and explaining that zero is used because those values do not matter for this calculation and are faster. The basis uses `sphten-liouv`, `IK-0`, inter-level 1, manually populated projections at levels 1-3, two `S3` symmetry groups, total `19F` coherence order zero, and projection `{1}`. Automatic `zte` state dropout is off by default. GPU enablement is commented out.

## Propagation and output

The initial state is proton `L+`; the NMR-assumption Hamiltonian is propagated in trajectory mode with a 1 ms step for 1000 steps. The source does not apply an explicit RF pulse with `step`; it starts from the transverse initial condition. `trajan(...,'correlation_order')` plots the contributions, with a logarithmic y axis and display range 1e-6 to 3. Those plot limits are not pass/fail criteria.

The order-resolved norms describe this trajectory within the specified fragments. They do not bound the spectral error of a lower correlation cut-off.

The two fluorines have equal shifts but different couplings to proton 11. Their scalar coupling can generate opposite fluorine coherence orders while conserving the sum. Screening each fluorine separately would remove this contribution to the proton dynamics.
