# COMSOL vertex field tables

`[labels,data]=comsol_fields(file_name)` reads the common 2D ASCII format for concentration and velocity imports. After the node count and three metadata lines, the header gives the column order starting with `% x y`. Use unique whitespace-separated names. Parenthesised units and parameter tags such as `@ q=4` annotate fields rather than naming additional columns. Export one parameter setting at a time: repeated names after annotation removal are ambiguous.

Each numeric row must match the number of labels. Rows remain in vertex order and values retain their original units. The calling reader selects fields and checks coordinates against the mesh.
