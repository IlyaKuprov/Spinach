# experiments/nmr_solids/pisema_trace.m

Use `crystal(spin_system,@pisema_trace,parameters,'nmr')` for coherent
static PISEMA in `zeeman-hilb`. Supply the nitrogen and proton channels
in that order in `parameters.spins`, for example `{'15N','1H'}`, even
when protons come first in the system. The
sequence rotates the input density matrix (`rho0`) about minus nitrogen
X by $\pi/2-\arctan\sqrt{2}$ before taking the first receiver overlap.

During the first segment, the RF and offset add
$2\pi\nu_1(N_y+\sqrt{3/2}\,H_x-N_z/\sqrt{2})$ to the static crystal
Hamiltonian, where $\nu_1$ is `parameters.rf` in Hz. During the second,
only this added term changes sign. The complex row trace contains
`npoints` overlaps with `coil`, separated by twice `pulse_time`
(seconds). There is no acquisition gap, relaxation, or chemical exchange.
