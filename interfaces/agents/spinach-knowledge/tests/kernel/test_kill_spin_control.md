# tests/kernel/test_kill_spin_control.m

Removing a spectator changes the dimension of a control problem even if the pulse acts only on the surviving spin. This regression compiles a two-proton Zeeman–Liouville transfer with `optimcon`, removes proton two, and requires a four-dimensional basis with no retained `control` field.
