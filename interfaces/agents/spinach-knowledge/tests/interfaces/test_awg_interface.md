# SpinJet acquisition file isolation

`test_awg_interface` exercises the MATLAB dispatcher and Python launcher with a substitute acquisition script. It requires the `python` command, not Xepr or hardware. The test checks the abscissa, signed quadratures, and preservation of an earlier real-channel file at the supplied prefix.
