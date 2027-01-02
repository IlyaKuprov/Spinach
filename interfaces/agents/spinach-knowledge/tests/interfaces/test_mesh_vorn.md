# COMSOL Voronoi weights

`test_mesh_vorn` uses a non-uniform rectangular grid so that neighbouring
interior cells have different areas. Repeating an inactive corner shifts the
index of the first interior site. The test requires rejection rather than
acceptance of the neighbouring cell's finite but incorrect area.
