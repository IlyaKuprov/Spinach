# Switching a scalar interaction

`interaction_switch` uses the coupled and decoupled rotating-frame Hamiltonians in turn. It acquires with `evolution` and carries the density matrix across each switch with `step`. The proton coherence evolves with the accumulated J-on time and stays constant during the off interval, with no state reset at either switch.
