# Second-order isotropic quadrupolar shift

`quad_iso_shift` returns the uniform powder average of the second-order energy difference `E(m_to)-E(m_from)` in Hz. Supply real scalar inputs and use the signed coefficient of `Iz` (`spin_system.inter.basefrqs(n)/(2*pi)` for spin `n`), not the absolute Larmor frequency. Both single- and double-quantum virtual paths contribute; the result vanishes with zero quadrupolar coupling and scales inversely with field at fixed coupling.
