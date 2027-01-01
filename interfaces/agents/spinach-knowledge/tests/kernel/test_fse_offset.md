# Static offset refocusing in fast spin echoes

With gradients off, ideal inversions should give a unit complex ratio between the 125 Hz and resonant echo centres. Two receiver phases recover the complex image as `x-1i*y`. Summing over readout pixels selects the centre sample up to a common scale. The inverse phase transform followed by `fftshift` restores echo order but retains any phase ramp from image centring. This ramp, echo polarity, and window weights cancel in each row's ratio. The first and last rows have zero window weight and are excluded.
