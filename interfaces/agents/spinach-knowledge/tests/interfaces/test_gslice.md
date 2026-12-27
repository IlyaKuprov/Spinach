# Gaussian scan export regression

Run `run_tests('pattern','interfaces/gslice')` to check that the final standard
orientation in each scan interval supplies the corresponding numbered input
and batch command. The test substitutes local file choices in a disposable
directory. Missing or incomplete orientations and scans without stationary
points must leave a pre-existing batch file intact and create no inputs.
