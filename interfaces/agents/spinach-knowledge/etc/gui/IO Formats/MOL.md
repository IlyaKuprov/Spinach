# etc/gui/IO Formats/MOL.cpp

[Implementation](https://github.com/IlyaKuprov/Spinach/blob/main/etc/gui/IO%20Formats/MOL.cpp)

The MOL reader uses the V2000 atom block to recover elements and positions. A V2000 `M  ISO` block overrides atom-block mass differences. Without it, differences are relative to the most abundant nuclide, not the default magnetic isotope. Hydrogen with difference +1 or explicit mass 2 imports as ²H; unlabelled H defaults to ¹H. Use absolute masses for elements without a reference nuclide. Unsupported labels raise an error. Fields may abut for long signed coordinates, so a parser change should include a fixed-width case rather than testing only whitespace-separated values. The explicit bond block is not the authority for the GUI's display bonds. Use SpinXML, not MOL, when the objective is to retain spin interactions and reference frames.
