# CUDA sparse-product regression

`test_cuda_product()` returns a standard Spinach regression result and is
registered as `kernel/cuda_product` in the main unit test suite. It compares
`cuda_sparse_by_sparse_mex` directly with CPU multiplication of the gathered
operands. R2026b Update 4 must execute the direct product. Other builds
must reject the direct call with the unsupported-build identifier before
the test compares the native wrapper with the reference.
Three square/rectangular shapes cover all four real/complex operand pairings,
with independently generated imaginary components and a reproducible random
stream that is restored on exit.

The absolute tolerance is a complex dot-product roundoff bound scaled by
`norm(abs(A)*abs(B),'fro')`, accounting for both CPU and GPU accumulation.
Checks also require native sparse GPU output. A MATLAB release before R2026b, missing usable GPU, compute capability below 7.5, or missing gateway
produces an explicit skip message; the specific
`MATLAB:mex:ErrInvalidMEXFile` loader error is also skipped. Other CUDA errors
and incorrect products remain failures.

Run `run_test('kernel/cuda_product')` after `compile_mex()` to exercise it.

Rounded real and complex GPU operands are multiplied on either side by an identity before inspecting their values. The output allocation must reflect only the surviving entry, for both narrow and wide matrices. A fully rounded-away operand must give an empty product.
