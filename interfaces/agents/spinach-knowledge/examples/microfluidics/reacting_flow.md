# examples/microfluidics/reacting_flow.m

## Model and transport

The chip geometry, crop and viewing limits are in metres. The supplied flow field is in m/s. The SI dataset preserves the original numerical model, not the inconsistent unit labels of the old export.

This example evolves concentrations on a cropped, inactivated COMSOL mesh with imported velocity data; it has no spin dynamics. Two competing second-order reaction channels are coupled to the shared flow-diffusion generator, with a fifth inert solvent component. The source sets `k1=2.0` toward exo and `k2=1.0` toward endo (bimolecular rate units `L/(mol*s)` for mol/L concentrations and seconds) and diffusion to `1e-13 m^2/s`. The mesh crop is x=`[0.2868, 0.2875]` and y=`[0.5760, 0.5790]`; the code also inactivates listed mesh indices. It seeds component 1 at cell 1240 with 0.50 and component 2 at cell 1246 with 0.25; these initial values have no unit specified, and the plotted fields are labelled a.u.

## Time stepping and observable

The script takes 280 steps of 20 seconds. At each step it evaluates the concentration-dependent reaction matrix in every cell, combines those matrices with the flow-diffusion generator, and advances the flattened state with `step`. Four mesh concentration fields are animated in a 2-by-2 plot: cyclopentadiene, acrylonitrile, exo-NBCN, and endo-NBCN. The source header describes runtime as seconds; this is not a measured runtime. No separate boundary-condition rule is stated beyond using the imported, cropped and inactivated mesh.

## Source

https://github.com/IlyaKuprov/Spinach/blob/main/examples/microfluidics/reacting_flow.m
