# test_ens_weight_traj

For a two-slice rotation, the time-resolved reference is √2[Sz cos θ + Sx sin θ]. Individual trajectories must preserve catalogue order and leave disabled rows empty. The average uses masses 1 and 3 in both matrix and column-vector representations; suppressing trajectories must leave the forward field empty. The result must contain exactly one averaged trajectory; both active trajectories and the average contain the initial state plus one state per slice.

Run with `run_test('optimcon/ens_weight_traj')`.
