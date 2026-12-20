# etc/gui/IO Formats/XYZ.cpp

[Implementation](https://github.com/IlyaKuprov/Spinach/blob/main/etc/gui/IO%20Formats/XYZ.cpp)

Use XYZ for geometry, not spin tensors. Each frame starts with a non-negative integer atom count and a comment line, followed by exactly that many four-field element/x/y/z rows. Even a comment that looks like an atom is skipped. Coordinates have scale one in the model's angstrom convention. Use the same atom count in every frame for complete replacement. Each frame updates atoms by row number starting at one, so a shorter frame leaves trailing atoms from the preceding geometry in the model. The final refresh includes these atoms when calculating display bonds. There are no isotope-specific coupling or shielding sections in this reader.
