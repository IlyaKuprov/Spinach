# Self-consistent one-axis CRAZED

Use `imaging(spin_system,@crazed_ddf,parameters)` for the complex signal after two ideal X pulses and two instantaneous whole-pitch gradient kicks. The sample is a uniform periodic grid; scalar coupling between like isotopes is supported. Molecular coherence filtering with `crazed` answers a different question.

With `needs={'ddf'}`, give all sites the same `frames` label. Separate frames would suppress transverse dipolar feedback between sites while retaining longitudinal coupling. The context calibrates each site against its longitudinal projection on `rho_ref` and its equilibrium density in `inter.magnetisation`. Changing the receive phantom changes detection, not feedback. An empty `needs` cell array keeps the same sample, preparation and receiver for the linear control. Sampling begins immediately after the second kick. Refine both spatial resolution and LG4 substeps to establish convergence.
