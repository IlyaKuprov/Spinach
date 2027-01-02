# etc/gui/IO Formats/SpinXML.cpp

[Implementation](https://github.com/IlyaKuprov/Spinach/blob/main/etc/gui/IO%20Formats/SpinXML.cpp)

Use SpinXML for the editable spin-system document. The reader maps external spin and reference-frame IDs to model objects; references need not be dense, one-based or listed in parent-before-child order. An omitted or zero `parent_reference_frame_id` denotes a root, not a link to frame 0. Give frames with children nonzero IDs and update all references when renumbering. An explicit interaction `reference_frame_id` of zero still refers to frame 0. Missing spin_b means a one-spin interaction, not a reference to the first nucleus. An omitted interaction frame defaults to the lab frame.

Tensor input may be given as a matrix or in principal-value representations with an orientation. For an interaction DCM, the columns of R are the principal axes expressed in the interaction frame. The reader constructs R D Rᵀ from the diagonal principal values D, and the writer saves the resulting tensor. On round trip compare actual atom pairs, lab-frame matrices, units and frame relationships; textual identity or unchanged external numbering is not the criterion. Molecular susceptibility is separate from the interaction collection and is not serialized by this writer. Preserve the Gaussian source or a susceptibility-bearing export if that property is needed later.
