# Time-resolved complex transmit-field gain

`rf_gain(w,gain)` multiplies each channel's two Cartesian rows, interpreted as one complex RF waveform, by a dimensionless complex gain for that channel at each time point. A rotating sample passing through a measured spatial RF map is one application. The complex argument changes the local RF phase, not the powder orientation or the initial rotor phase.

Use the same waveform time grid for the field map, including the endpoint for the trapezium integrator. The optional Jacobian is real, sparse, and block diagonal in MATLAB's column-major ordering; it does not mix times or physical channels. Density and receive-sensitivity weights belong in the ensemble average, not in the transmit gain.
