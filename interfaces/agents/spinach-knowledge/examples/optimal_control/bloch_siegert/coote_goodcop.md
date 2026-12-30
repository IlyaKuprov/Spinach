# examples/optimal_control/bloch_siegert/coote_goodcop.m

- Signature: `coote_goodcop()`
- Source: [coote_goodcop.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/optimal_control/bloch_siegert/coote_goodcop.m)
- [Coote et al.](https://doi.org/10.1038/s41467-018-05400-4)

## Pulse design

GOODCOP targets 135 μs of free Cα evolution during a 150 μs pulse (75 slices, 15 kHz peak). The Cα band is 35–75 ppm.

The single ¹³C model at 18.8 T uses a 53.2 ppm carrier. At 100 Cα offsets the inputs alternate between Ix and Iy. At 30 CO offsets (165–185 ppm) the target is Iz to −Iz. The signed nuclear offset is applied through `-Lz` throughout.

Spinach reoptimises the pulse with GRAPE and regularised BFGS from a random start, rather than importing a published waveform. The radial `amp_tanh` map bounds the combined XY nutation rate during both optimisation and replay. Ordinary rotating-frame propagation includes the off-resonant action of the pulse. No additional counter-rotating correction is applied.

## Profiles

The longitudinal response to Iz is evaluated over 0–200 ppm. Both transverse inputs are propagated at every Cα offset. Undoing the target free evolution and removing the initial phase gives the residual phase in degrees. A small phase error alone does not establish preservation of transverse amplitude; compare the longitudinal passband as well.
