# Refocused finite-gradient CRAZED echo

The excitation pulse steps through X, Y, −X, and −Y at fixed mixing and refocusing phases. The two finite lobes have the same amplitude and a 1:2 duration ratio. Their timing and the centred refocusing pulse are included when placing the echo. Each row of the output contains four complex shots at a single echo time; phase-cycle before taking a magnitude. Absolute amplitude calibration is a separate gradient-free acquisition.

The shortest first evolution is `grad_dur+pulse_dur`, and the shortest echo build-up is `2*(grad_dur+t1)+pulse_dur`. At the first limit the mixing pulse follows the first gradient immediately. At the second the receiver samples at the end of the refocusing pulse.
