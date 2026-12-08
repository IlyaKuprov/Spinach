# tmSPICE N-to-CA transfer replay

This reduced example couples the four-spin N–CA–CO–CB model to two sampled spatial RF trajectories. The receive magnitude is already included in the source spatial quadrature weights. The orientation, starting rotor phase, and spatial sample jointly identify each drift/map pair. Each map is interpolated periodically at the propagation midpoints for each starting phase and reused across powder orientations. Neither the transmitter phase nor the receive magnitude is inferred from a fitted pulse.

The replay reports the bare and unity-map transfers and the signed linked-ensemble transfer before and after a short optimisation. Delivered energy is the integral of squared angular RF amplitude, averaged uniformly over starting phase and with the receive-inclusive spatial weights; it does not depend on powder orientation. It is not a reproduction of the published full-grid optimisation.
