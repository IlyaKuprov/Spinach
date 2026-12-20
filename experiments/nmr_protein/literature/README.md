# Reproducing protein NMR experiments

**HN(CO)CA — Bax and Ikura (1991), Fig. 1, p. 100.** At a ¹³C frequency
of 150.9 MHz, the printed caption specifies a ¹³C 90° pulse width of
**55 µs**, not the 55 ps returned by PDF text extraction.

**HACA(CO)NH — Feng et al. (1996), Fig. 2C, p. 100.** Use the caption's
55 Hz for ¹J(Cα–C′) and 35 Hz for ¹J(Cα–Cβ). The discussion on p. 103
assigns 35 Hz to Cα–C′. For glycine, which has no Cβ, the sine factor in
Eq. 4 at 2Tc = 26 ms is −0.976 with 55 Hz, but +0.279 with 35 Hz.

**HNCO — Kay et al. (1990), Fig. 6B–C, p. 509.** Do not use the 3D
spectrum to benchmark acquisition time or sensitivity per hour without
independent acquisition records. The caption gives 32 × 64 complex
indirect points and 128 scans per hypercomplex pair. At 1.16 s between
scans, the 262,143 intervals alone take 84.47 h, exceeding both the
caption's 46 h and the text's 43 h. Four repetitions of the stated
16-step cycle give 64 scans, but the actual scan count is unclear.
