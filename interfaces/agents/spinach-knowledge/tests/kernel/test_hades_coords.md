# test_hades_coords

Two orthonormal basis coefficients expand into three Cartesian time slices; the second calculation uses three phases and fixed amplitudes. Both returned scores must agree with Cartesian evaluations at the same pulse. The phase distortion has one output and verifies the RF magnitude at each slice after multiplication by the nominal power. The distortion doubles the calibrated field, and the independent Cartesian reference applies that gain explicitly with the distortion disabled.

The phase wrapper must reject both reduced and square Cartesian bases before applying the distortion.

Run with `run_test('optimcon/hades_coords')`.
