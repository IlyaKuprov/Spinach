# Absolute spin signals and first-order transfer

The mixed-species test checks the same state against physical concentrations and magnetisations in all three density-matrix formalisms. A proton transfers to a proton-deuteron pair. The incoming deuteron carries no spin order, so tracing over it must leave the transferred proton signal unchanged. Other blocks include a vacant site and a spin-free pool.

For the preparation proportional to the identity plus half the total longitudinal spin, each spin contributes its mean squared magnetic quantum number times half the concentration: `c*I*(I+1)/6`. This gives `c/8` for a proton and `c/3` for a deuteron. Comparing these amplitudes and their time derivatives catches a wrong density or detector scale even when two formalisms agree with one another. Converting the spherical tensor density of the same mixture with `sphten2zeeman` must give the Zeeman density without a further dimension factor.
