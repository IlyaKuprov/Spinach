# Distant dipolar Hamiltonian on the spin basis

The imaging context calls this builder with its static spin–space Hamiltonian. It returns the total Hamiltonian as a function of time and the current stage state. Local Cartesian probes, isotope factors and the spatial field law are prepared once per context call. For periodic or isolated Cartesian grids this includes the FFT multiplier; the one-axis grating uses the mean and its deviation directly.

Each site supplies its equilibrium density from `spin_system.inter.magnetisation`, calibrated against its own longitudinal projection on `rho_ref`. All sites see the longitudinal field. Only sites in the source's rotating frame see its transverse components. Specifying the same frame number for different isotopes is invalid. The receive coil does not enter the feedback law. A custom linear field map must accept an N-by-3 array in A/m and return three real finite components in tesla for each voxel.
