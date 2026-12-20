# examples/liquid_crystals/rdc_twospin.m

Source: [examples/liquid_crystals/rdc_twospin.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/liquid_crystals/rdc_twospin.m)

## System and phenomenon

A two-spin 1H–13C C–H system is used to simulate a CLIP-HSQC spectrum in a liquid crystal. The code supplies a user-defined order matrix and requests residual-dipolar-coupling support (`parameters.needs={'rdc'}`).

## Model and parameters

At 5.9 T, the 1H and 13C shifts are 5.0 and 65.0 ppm, respectively, and the scalar coupling is 140 Hz. The displacement from 1H to 13C is `[0.6 0.7 0.8]` Å. The order matrix `diag([1e-3 2e-3 -3e-3])` projects the dipolar tensor calculated from this displacement to give the residual dipolar coupling. It uses the `sphten-liouv` formalism with no basis approximation.

The CLIP-HSQC call uses `parameters.J=140`, sweeps `[3000 1000]`, offsets `[4250 1200]`, `128` points per dimension and zero-fills to `[512 512]`; the displayed axis units are ppm. The selected spin order is `13C`, then `1H`.

## Calculation and observable

`liquid(spin_system,@clip_hsqc,parameters,'nmr')` returns two FIDs. The phase-cycled States components `fid.pos` and `fid.neg` select 13C coherence orders +1 and −1, respectively. Both use the same 1H receiver. After squared-cosine apodisation and separate F2 transforms, the example Fourier transforms the sum `f1_pos+conj(f1_neg)` along F1. The plotted observable is the real part of the resulting 2D spectrum.

## Scope

The calculation uses one fixed order matrix and one scalar coupling for this two-spin system.
