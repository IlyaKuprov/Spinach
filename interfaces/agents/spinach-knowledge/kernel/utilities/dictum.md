# kernel/utilities/dictum.m

## Purpose

Overrides default assumptions about which interaction terms survive rotating frame transformations, as originally set by `assume.m`. One spin selection modifies Zeeman interaction assumptions; a two-spin selection modifies coupling assumptions.

## Behaviour

- Syntax: `spin_system=dictum(spin_system,spins,strength)`.
- Calls the internal `grumble` function first to enforce consistency: `spin_system.inter.coupling.strength` and `spin_system.inter.zeeman.strength` fields must exist (i.e. `assume()` must have been run before calling this function), `strength` must be a character string, and `spins` must be either a vector of one or two positive integers not exceeding `spin_system.comp.nspins`, or a cell array of one or two character strings matching isotopes present in the system. Otherwise the function errors out.
- Numerical specification with two spins: reports and replaces the coupling assumption on each existing record of that pair.
- Numerical specification with one spin: reports the previous Zeeman assumption, sets `spin_system.inter.zeeman.strength{spins}` to the new strength, and reports the new assumption.
- Isotope specification with two strings: visits existing records in either isotope order, reporting and replacing their coupling assumptions.
- Isotope specification with one string: loops over all spins whose isotope name matches, and for each reports the previous Zeeman assumption, sets `spin_system.inter.zeeman.strength{n}`, and reports the new assumption.
- Any other input syntax raises the error `'incorrect input syntax.'`.
- Reporting is done via the `report` function, printing the spin indices, isotope names, the old assumption, and the new assumption.

For distinct spin numbers or isotope names, the two characters of `z*`, `*z`, `z+`, `+z`, `z-`, and `-z` refer to the selected spins in the order supplied. A reverse record gets the reversed label so that the same physical spin carries the longitudinal operator even when both records contribute. Identical isotope names do not distinguish the endpoints: the label then applies in record order. Use spin numbers to specify a direction in that case.

## Inputs and outputs

**Inputs**

- `spin_system` — Spinach spin system information object coming out of `assume.m`.
- `spins` — a vector with one or two numbers, or a cell array with one or two strings, e.g. `[2 4]` or `{'1H'}`. One element causes Zeeman interaction assumptions to be modified; two elements cause coupling assumptions to be modified.
- `strength` — new strength specification; see the source code of `assume.m` for the available strength specs.

**Outputs**

- `spin_system` — updated Spinach spin system information object that will be used by `hamiltonian.m` to build the Hamiltonian.

## References

- Source: [kernel/utilities/dictum.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/dictum.m)
- Spin Dynamics Wiki: [dictum.m](https://spindynamics.org/wiki/index.php?title=dictum.m)
