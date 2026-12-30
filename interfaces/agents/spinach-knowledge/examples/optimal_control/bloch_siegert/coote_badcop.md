# examples/optimal_control/bloch_siegert/coote_badcop.m

- Signature: `coote_badcop()`
- Source: [examples/optimal_control/bloch_siegert/coote_badcop.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/optimal_control/bloch_siegert/coote_badcop.m)
- Publication cited in the source: [Coote et al. DOI 10.1038/s41467-018-05400-4](https://doi.org/10.1038/s41467-018-05400-4)

## Pulse design

BADCOP targets 910 μs of free Cα evolution during a 1 ms pulse (200 slices). Each design inverts 60 additional Cβ offsets. Design bands are not measured inversion widths.

- BADCOP1: 5.94 kHz peak, Cβ inversion 5–37 ppm, Cα evolution 40–72 ppm.
- BADCOP2: 4.87 kHz peak, Cβ inversion 28–35 ppm, Cα evolution 40–72 ppm.
- BADCOP3: 7.22 kHz peak, Cβ inversion 10–45 ppm. Following the reported loss of glycine signals, the Cα passband starts at 47 ppm rather than requesting incompatible rotations at 40–45 ppm.

For BADCOP2 and BADCOP3 the longitudinal preservation grid spans 5–80 ppm outside the inversion band with a 2 ppm transition margin on either side. This margin is a modelling choice, not a published pulse specification.

The single ¹³C model at 18.8 T uses a 53.2 ppm carrier. At 100 Cα offsets the inputs alternate between Ix and Iy. At 30 CO offsets (165–185 ppm) the target is Iz to −Iz. The signed nuclear offset is applied through `-Lz` throughout.

Spinach reoptimises the pulse with GRAPE and regularised BFGS from a random start, rather than importing a published waveform. The radial `amp_tanh` map bounds the combined XY nutation rate during both optimisation and replay. Ordinary rotating-frame propagation includes the off-resonant action of the pulse. No additional counter-rotating correction is applied.

## Profiles

The longitudinal response to Iz is evaluated over 0–200 ppm. Both transverse inputs are propagated at every Cα offset. Undoing the target free evolution and removing the initial phase gives the residual phase in degrees. A small phase error alone does not establish preservation of transverse amplitude; compare the longitudinal passband as well.
