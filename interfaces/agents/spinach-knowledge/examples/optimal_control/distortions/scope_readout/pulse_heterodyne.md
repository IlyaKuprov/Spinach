# examples/optimal_control/distortions/scope_readout/pulse_heterodyne.m

Source: [examples/optimal_control/distortions/scope_readout/pulse_heterodyne.m](https://github.com/IlyaKuprov/Spinach/blob/main/examples/optimal_control/distortions/scope_readout/pulse_heterodyne.m)

- Signature: `pulse_heterodyne()`

## Purpose and inputs

This script processes an imported oscilloscope trace of a proton optimal-control pulse and compares it visually with the ideal pulse waveform. The source comment describes the recording as made with a 1-GHz oscilloscope through the same probe's 13C coil. It loads `expt_data` from `scope_readout.mat`, and loads `pulse` from `ideal_pulse.mat`; it does not simulate an oscilloscope or generate the measured input. The imported trace is therefore distinct from the ideal control waveform and from the Spinach simulations in the RLC examples.

## Processing and plots

The nominal 0.8 ns sample interval sets both the raw time axis (seconds from sample zero) and the heterodyne clock at 500.1029395 MHz. Deriving that interval from the stored single-precision timestamps would accumulate a phase error of about 2.10 radians across the recording. It separately resamples the returned real and imaginary components by 1/20,000, retains the first scope timestamp and every 20,000th timestamp thereafter, and forms the complex signal. An empirical phase correction of 2.338 radians is applied. The measured complex trace is scaled so its peak amplitude matches that of the ideal waveform; the ideal pulse's two rows are interpreted as the real and imaginary controls, and a zero column is appended before plotting on a 0-to-0.1-second theoretical grid.

The figure compares the envelope, in-phase component, and out-of-phase component, with the component plots limited to 0–0.05 seconds. These are visual comparisons after the stated phase and peak-amplitude adjustments; the script does not calculate a fit score, report calibrated field values, or itself establish hardware validation.
