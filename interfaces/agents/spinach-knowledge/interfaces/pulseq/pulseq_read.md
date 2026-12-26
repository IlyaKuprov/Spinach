# interfaces/pulseq/pulseq_read.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/interfaces/pulseq/pulseq_read.m)

Use `seq=pulseq_read(filename)` to read a local Pulseq 1.4.1 text file
for proton replay. Supply a character row or string scalar. The supported
events are resonant RF on the default raster or two equal complex samples
at explicit start and end times, trapezoidal gradients, delays and resonant
ADC. Other versions, arbitrary gradients, other RF time shapes, non-zero
offsets and non-zero extension IDs are outside this interface. A signature
section is not a verification of authenticity.

Pass the result unchanged to pulseq_acquire. Block durations, event delays,
RF cell widths, ramp and plateau durations, and dwell times are integer
half-nanosecond ticks. The file itself uses seconds for raster definitions,
microseconds for delays and trapezoid times, and nanoseconds for dwell.
Block IDs survive import; event references become library row indices,
with zero for an idle channel. Shared shapes are stored once, as samples
rather than compressed differences. RF amplitudes are Hz, gradient
amplitudes Hz/m, phase shapes turns and event phases radians.
