# interfaces/comsol/comsol_velo.m

[MATLAB source](https://github.com/IlyaKuprov/Spinach/blob/main/interfaces/comsol/comsol_velo.m) · [Spinach Wiki: comsol_velo.m](https://spindynamics.org/wiki/index.php?title=comsol_velo.m)

## Purpose and call

`mesh = comsol_velo(mesh,file_name)` reads vertex velocities from a COMSOL ASCII flow-velocity export and adds them to an existing mesh structure, normally one returned by `comsol_mesh`.

## Accepted input and transformation

`file_name` must satisfy `ischar`. After `% Nodes: N` and three metadata lines, the field header must begin with `% x y`. The reader uses the unique `u` and `v` labels, not fixed offsets. Both `% x y meshelement u v` and `% x y v p u` therefore identify the same velocity components; pressure and mesh element numbers are not velocities. [comsol_fields](comsol_fields.md) checks row widths and strips units and parameter tags. The routine compares the file's coordinate vectors with `mesh.x` and `mesh.y` in their existing order. It raises an error if either vector's 1-norm difference exceeds `1e-6`; it does not reorder or interpolate the readouts.

## Output and units

The returned mesh is the input structure with `mesh.u` and `mesh.v` added as column vectors at the vertices. Coordinate and velocity numbers are copied without unit conversion, so their units are those of the COMSOL export. The function returns the updated structure and no separate status value.

## Guardrails

The explicit file-name check is `ischar(file_name)`; coordinate consistency is checked by the stated aggregate tolerance. The input mesh is otherwise assumed to provide compatible coordinate vectors.
