# HN(CA)CO constant-time window

`kernel/hncaco_grid` checks the zero-based 15N time grid through the liquid context. With a 3000 Hz sweep and a 25 ms window, point 76 must remain in the returned FID, but point 77 would require a negative delay after the N/CA inversion and must trigger the timing error.
