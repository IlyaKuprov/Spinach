# Crystallite on a spinning rotor regression

The `kernel/rotor_orient` test uses one carbon with a rhombic shielding tensor in the high-field frame. A rotor along the magnet at zero phase must reproduce `orientation()`; a rotor phase must equal a rotation around the rotor axis composed after the crystallite rotation through `euler_sup`; the average over seven equally spaced phases at the magic angle must vanish while the individual Hamiltonians do not. The output must follow the shape of the phase array, and a spinning axis that is not normalised must be rejected.
