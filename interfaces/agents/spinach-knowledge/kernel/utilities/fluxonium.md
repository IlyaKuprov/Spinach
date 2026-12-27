# kernel/utilities/fluxonium.m

Source: https://github.com/IlyaKuprov/Spinach/blob/main/kernel/utilities/fluxonium.m

`fluxonium` takes charging, Josephson, and inductive energies in Hz and reduced external flux in radians. It returns the Hamiltonian in rad/s, the Cooper-pair number operator, and the phase operator in the linear oscillator basis.

The oscillator energies in Hz are `sqrt(8*ec*el)*(k+1/2)` for every retained occupation, including the highest. Squaring truncated charge and phase matrices instead loses the excursion to the first omitted state and back. The Josephson term uses the matrix cosine of the truncated phase shifted by the external flux. Increase the basis size until the transitions of interest converge.
