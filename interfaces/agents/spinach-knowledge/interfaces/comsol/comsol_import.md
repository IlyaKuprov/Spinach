# interfaces/comsol/comsol_import.m

- Signature: `mesh=comsol_import(comsol)`
- Source: [interfaces/comsol/comsol_import.m](https://github.com/IlyaKuprov/Spinach/blob/main/interfaces/comsol/comsol_import.m)
- Wiki: [comsol_import.m](https://spindynamics.org/wiki/index.php?title=comsol_import.m)

## Purpose and input structure

Imports and preprocesses a 2D COMSOL mesh and vertex-centred flow velocities. The required `comsol` structure contains:

- `mesh_file`: character-array path to a COMSOL ASCII file with vertex coordinates followed by `edg`, `tri`, and `quad` sections in that order. Each section needs its `# type name` marker, a `number of elements` count, and one column header line, even for zero elements. Supply two, three, or four zero-based vertex indices per element, respectively.
- `velo_file`: character-array path to a COMSOL ASCII file with vertex-centred flow velocities in [comsol_velo format](comsol_velo.md).
- `crop`: a two-element cell array `{[xmin xmax],[ymin ymax]}`; in metres; each interval must be numeric, real, have two elements, and have its first limit below its second.
- `inactivate`: a numeric row vector of one-based vertex indices to deactivate, from 1 through the **cropped** vertex count. Cropping renumbers retained vertices in their original order.

The validator requires a struct, both character-array paths, and all four fields. `mesh_inact` rejects indices above `numel(mesh.x)` after cropping.

## Processing and return value

Returns a mesh structure, not a modified `comsol` input. The wrapper calls these Spinach routines in order:

1. `comsol_mesh(comsol.mesh_file)` imports coordinates, edges, triangles, and quadrilaterals.
2. `comsol_velo(mesh,comsol.velo_file)` adds the vertex-centred velocity data.
3. `mesh_crop(mesh,comsol.crop)` retains the requested rectangular region.
4. `mesh_inact(mesh,comsol.inactivate)` deactivates the selected vertices.
5. `mesh_vorn(mesh)` computes the Voronoi tessellation.
6. `mesh_preplot(mesh)` prepares plotting auxiliaries.

The documented result contains geometry fields `.x`, `.y`, and `.idx`; velocity fields `.u` and `.v`; Voronoi data `.vor`; and fast-plot data `.plot`. The paired files must share the length unit declared in the field header. After matching the raw vertices, the importer converts coordinates to metres before cropping and tessellation. Supply velocities in m/s; they are independent of the length unit. Voronoi weights are in square metres.

## Dependencies and guardrails

The six routines above are required dependencies. Character-array rather than string-scalar path inputs are required by the local `ischar` checks. Crop bounds must be ordered as specified, and inactivation entries must be positive integers in a row vector.
