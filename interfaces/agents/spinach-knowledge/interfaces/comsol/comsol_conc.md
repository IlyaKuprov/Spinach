# interfaces/comsol/comsol_conc.m

- Signature: `spin_system=comsol_conc(spin_system,file_name)`
- Source: [interfaces/comsol/comsol_conc.m](https://github.com/IlyaKuprov/Spinach/blob/main/interfaces/comsol/comsol_conc.m)
- Wiki: [comsol_conc.m](https://spindynamics.org/wiki/index.php?title=comsol_conc.m)

## Purpose and inputs

Reads concentration data from a COMSOL ASCII 2D export into an existing Spinach mesh. `file_name` must be a character array, and the input `spin_system` must have a `mesh` field. The routine subsequently uses `spin_system.mesh.x` and `spin_system.mesh.y` as the reference vertex coordinates.

After `% Nodes: N` and three metadata lines, the field header must begin with `% x y`. Supply only concentration expressions and an optional `meshelement` field. The reader removes that field by name wherever it occurs and keeps the remaining species in export order. For example, both `% x y cA cB` and `% x y meshelement cA cB` yield two species. No concentration-unit conversion is performed.

## Transformation and return value

The imported concentration values become `spin_system.mesh.c`, with one row per read record and one column per concentration field. The input coordinate columns are not copied into the mesh. The function returns the updated `spin_system`.

After loading, it compares the imported x and y coordinate vectors separately with `spin_system.mesh.x` and `spin_system.mesh.y`; a 1-norm difference greater than `1e-6` raises a vertex-location error. The routine reports the readout count and the number of concentration columns through Spinach's `report` function.

## Guardrails and dependencies

The explicit input checks are limited to the character-array test for `file_name` and presence of `spin_system.mesh`. [comsol_fields](comsol_fields.md) checks the field labels and row widths. An export with no species is rejected. Spinach cannot infer whether some other expression represents a non-concentration quantity; exclude unrelated fields when exporting.
