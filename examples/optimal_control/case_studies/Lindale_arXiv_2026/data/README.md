# Alanine powder and RF quadratures

Lindale, Sarkar, and Reif, [arXiv:2612.01801v1](https://arxiv.org/abs/2612.01801v1), used these tables from the authors’ [SPINFORGE Reference directory](https://github.com/jacoblindale-dotcom/SPIN_FORGE/tree/a119534a1c761388fa780ba47aebd3a989f97158/SpinForge/Reference). These original text files are bundled here unchanged; the examples do not download them. Paths below are relative to that upstream checkout.

| Upstream path | Bytes |
|---|---:|
| `SpinForge/Reference/ref_0p7a_64p_Cxfit.txt` | 14,696 |
| `SpinForge/Reference/ref_0p7a_64p_Cyfit.txt` | 14,681 |
| `SpinForge/Reference/ref_0p7a_64p_Hxfit.txt` | 14,696 |
| `SpinForge/Reference/ref_0p7a_64p_Hyfit.txt` | 14,681 |
| `SpinForge/Reference/ref_0p7a_64p_weights.txt` | 4,800 |
| `SpinForge/Reference/ref_0p7u_8p_Cxfit.txt` | 1,842 |
| `SpinForge/Reference/ref_0p7u_8p_Cyfit.txt` | 1,839 |
| `SpinForge/Reference/ref_0p7u_8p_Hxfit.txt` | 1,842 |
| `SpinForge/Reference/ref_0p7u_8p_Hyfit.txt` | 1,839 |
| `SpinForge/Reference/ref_0p7u_8p_weights.txt` | 600 |
| `SpinForge/Reference/ref_rep3_25.txt` | 2,613 |

The first line of the REPULSION file is a header. Subsequent rows contain the three Euler angles in degrees and the crystallite weight. A Spinach-generated `repulsion(25,4,niter)` grid is a different quadrature: the orientations depend on its random starting vectors and the routine returns uniform weights. It is not a replacement for a pointwise comparison.

The five files per RF map are the volume weights and the sinusoid amplitude, phase in radians, and DC term for each real/imaginary fit to the calculated transmit fields. The 8- and 64-point maps have 8 and 64 axial points in three radial layers, giving 24 and 192 volume elements, respectively. The measured sample profile informed the adaptive weights; a generic coil-field calculation does not supply these weights or fitted coefficients.

## Differences from the deposited model

The examples follow the paper's three rotor phases and Table 1 training populations (8 and 32 coil elements); the deposited code draws from six phases and its 16-core rule uses 16 and 32 elements. Spinach divides by active mass rather than by the deposited fixed first-sixth coil denominator. For the 8-point map, the monitor coil mass is 0.2793478083, the Spinach 8-element training mass is 0.5573156930, and the deposited 16-element mass is 0.8896042484 (3.185 times its fixed denominator); the 64-point training and monitor masses coincide. Both Spinach fits start from the same seed-generated pulse without the deposit's screening or conditional retargeting. Spinach bounds the RF smoothly, takes two GRAPE nodes per step instead of three, and uses a native secular proton-proton flip-flop coefficient twice that of the deposited SPINFORGE model.
