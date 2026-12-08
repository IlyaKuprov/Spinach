# Shifted-echo STMAS

`stmas` is a `singlerot` callback for one spin-3/2 87Rb nucleus in `zeeman-liouv`. Three finite x pulses excite satellites, convert to CT+, and invert before CT− detection. The conversion starts at the same rotor phase for each indirect increment; the inversion phase follows the actual elapsed time. Direct samples begin immediately after inversion. The complex result has direct time in rows and indirect time in columns; the dwells are one rotor period and 17/9 rotor periods, respectively. The spectral widths are the reciprocals of those dwells.

Supply the initial and detection states to `singlerot` in spin space. The context sets `parameters.spc_dim` and lifts both states into rotor space. At the callback boundary each state is a column of length `16*parameters.spc_dim`, and the three numeric generators are square matrices of that order.
