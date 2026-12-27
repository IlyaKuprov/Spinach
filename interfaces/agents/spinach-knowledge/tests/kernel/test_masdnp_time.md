# Fractional MAS DNP irradiation

`kernel/masdnp_time` tests the rotor average of an isolated resonant electron.
Its longitudinal projection follows the cosine of the nutation angle. A
rotation of 3π/2 per period is indistinguishable from −π/2 at a period
boundary but not between boundaries. Sampling after one slice, a whole
period, and a whole period plus two and a half slices distinguishes these
rotations without relying on a matrix logarithm.
