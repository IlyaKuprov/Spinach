# periodic_mas_trace.m

Compares periodic acquisition and chronological time stepping with `step` on the same rotor grid for a single carbon crystallite. The equal-grid comparison scales its tolerance with FID amplitude, accumulated matrix-product roundoff, and rounding of the diagonal energy gap by `rotor_stack`. It separately checks convergence under grid refinement at fixed acquisition dwell.
