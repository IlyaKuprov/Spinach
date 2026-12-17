# test_periodic_fid.m

The `kernel/periodic_acquire` regression compares complex FIDs from a shifted, noncommuting RF and drift period against direct chronological propagation. Sampling every tick exercises every prefix; sampling at period boundaries must reproduce the decimated reference using the identity prefix. A non-Hermitian receiver distinguishes the two signs of precession.

Single-tick dwells on 41- and 115-node grids exercise roundoff in recovering an integer tick count. Rejection checks cover asynchronous timing, RF of the wrong period length, nonzero relaxation, and nonnumeric state and receiver matrices of the correct size.
