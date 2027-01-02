# Uniform field and gradient echo

`field_profile_echo` uses the imaging context to compare a uniform offset alone with the same offset under a reversed linear field gradient. Dividing by the offset-only signal isolates the spatial response. Its reference is the discrete average over the equally weighted voxel centres spaced by `dims/npts`, not the continuous sinc limit.
