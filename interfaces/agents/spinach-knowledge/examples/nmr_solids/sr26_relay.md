# examples/nmr_solids/sr26_relay.m

Compares signed longitudinal transfer for a directly coupled pair and a
relay-only three-spin network. Both finite-pulse schedules use two identical
recoupling arms with total double-quantum selection between them. The shared
time axis includes both arms. At count `k` each arm contains `k` blocks of
16 rotor periods, giving `32k` periods in total (3.2 ms per count at 10 kHz).

The schedules are taken from `homonuclear_recoupling/SR26_CC.in` and
`homonuclear_recoupling/S3SR26_SiSi_varydist.in` in the dnp-grenoble inputs.
The first refers to the fumarate example in Teymoori et al.,
[J. Magn. Reson. 261, 205–220, Fig. 3c](https://doi.org/10.1016/j.jmr.2015.09.004);
the second is a silicon double-quantum buildup. The three-spin model uses a
single crystal, not either source's powder conditions.
