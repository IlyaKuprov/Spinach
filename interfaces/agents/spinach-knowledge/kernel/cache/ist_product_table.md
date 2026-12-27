# kernel/cache/ist_product_table.m

`[product_table_left,product_table_right]=ist_product_table(mult)` returns left- and right-action structure coefficients for the irreducible spherical tensor basis `T` built by `irr_sph_ten(mult)`. The input is an integer multiplicity `mult >= 2`; the basis has `mult^2` elements. Each output is an N-by-4 numerical array of nonzero `[n m k value]` records, with one-based tensor indices.

Let `E{j}=T{j}/norm(T{j},'fro')`. Only the acting tensor `T{n}` retains its original scale:

- A left-table record `[n m k value]` gives the coefficient of `E{k}` in `T{n}*E{m}`.
- A right-table record `[n m k value]` gives the coefficient of `E{k}` in `E{m}*T{n}`.

The implementation computes norms with `hdot` and projects each product onto `E{k}`. This is the left/right multiplicative-action convention associated with Eq. 7.18 in the first edition of IK's book; the source notes that the book omits its normalisation. `lm2lin` and `lin2lm` translate between single and double indices.

For `mult == 2`, the 16-row coordinate tables are hard-coded and returned without a disk-cache lookup. Multiplicities 3–16 use the shipped `ist_product_table_<mult>.mat` names. Higher multiplicities use `ist_product_table_cg_<mult>.mat` to avoid reusing local tables from repeated lowering. Both are stored beside the function: an existing cache is loaded, or tables are built and saved as v7.3 when possible. A failed save raises a warning but leaves the computed outputs available.

[MATLAB implementation](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/cache/ist_product_table.m) · [Spinach Wiki](https://spindynamics.org/wiki/index.php?title=ist_product_table.m)

Projection conservation, the angular-momentum triangle, and the zero-projection odd-rank-sum rule skip analytically forbidden contractions. Remaining exactly zero floating-point results are omitted without an amplitude threshold. The shipped MAT-files contain coordinate records under the original cache filenames.
