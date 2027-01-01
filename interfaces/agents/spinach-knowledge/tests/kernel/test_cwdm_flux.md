# tests/kernel/test_cwdm_flux.m

The independent flux row-mask reference derives the generator from input rates and direct-sum basis labels, without reading the compiled flux records.

Checks intermolecular spin replacement as an explicit additive `A+B -> A+B` record. A two-spin molecule exchanges one spin with a one-spin pool; matching preserves the other molecular spin. Single-spin magnetisation transfers both ways, intramolecular orders involving the departing spin decay, and unaffected internal orders survive.

The test verifies zero concentration derivatives at independently sampled populations, magnetisation conservation, and agreement between the nonlinear production stepper and an exponential of the generator frozen at its invariant concentrations. This freezing is valid for time-independent additive replacement with no concentration-changing reactions; it is not a general mass-action approximation.

Detection and reference operator vectors use the three-argument unweighted `coil_state` primitive.

Current interface note: flux rates/type live at inter.flux_rate and inter.flux_type, then spin_system.rlx.flux_rate (column-major ordered source, destination, and rate records) and spin_system.rlx.flux_type. The independent generator reference still reads the input rate matrix. Selecting 'flux' in inter.relaxation activates the contribution; tests of prior automatic or chemistry-owned behavior are historical, not current API assertions.

A separate intramolecular check compares the full generator for transfer across a spectator against explicit tensor destinations. A restricted basis with equal correlation counts but different spectators must be rejected.
