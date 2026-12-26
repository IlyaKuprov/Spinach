# experiments/imaging/pulseq_acquire.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/experiments/imaging/pulseq_acquire.m)

Use `out=imaging(spin_system,@pulseq_acquire,parameters)` with
`parameters.seq=pulseq_read(filename)`, `parameters.spins={'1H'}`,
`parameters.offset=0` and a positive `parameters.max_step` in seconds.
This sequence requires explicit Liouville matrices, static kinetics and
a spatial axis for every non-zero gradient. Supply initial and coil
columns directly (spin index fastest) or via imaging phantoms.

RF is held over each cell with the physical proton Zeeman sign. The
gradient operators already contain the Zeeman interaction; the conversion
from Hz/m to T/m uses the proton magnetogyric ratio. The exponential
midpoint rule resolves simultaneous fields, including linear ramps.
Refine the ramp step and the spatial grid independently.

Use an L- coil to observe M+. The receiver multiplies the projection
by the exponential of minus i times the ADC phase. Returned columns
are complex samples (`out.fid`), absolute dwell centres in seconds
(`out.t`) and original block IDs (`out.block`), not reconstructed images.
