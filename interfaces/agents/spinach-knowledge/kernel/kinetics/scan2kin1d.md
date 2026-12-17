# Methyl rotation from a periodic scan

[scan2kin1d](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/kinetics/scan2kin1d.m) orders the three wells by increasing angle modulo 360 degrees. The highest sampled energy on each circular arc is a shared transition level. This includes the arc through zero. Flat intervals do not create additional extrema.

With well energy G_n and transition level B, the rate from n to m is (k_B T/h) exp[(G_n-B)/(RT)]. The reverse jump uses the same B, so Boltzmann populations balance the fluxes. With three equivalent sites and equal barriers the off-diagonal rate is half the inverse mean residence time, not the inverse population relaxation time.

Use molar energies in J/mol and temperature in kelvin. The [Eyring relation](https://goldbook.iupac.org/terms/view/T06470) assumes activation free energies here with unit transmission. Replacing free energies by electronic energies neglects entropic contributions. Sampling resolution limits the accuracy of the barrier tops.
