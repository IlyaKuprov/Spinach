# Complex finite-difference Jacobians

`kernel/complex_jacobian` checks phase preservation at a real-valued centre and compares a rotating signal with its cosine and sine quadratures. A seventh power leaves a sixth-order term in the centred differences, so a quarter turn tests invariance of a nonzero error estimate. Equal real and imaginary terms test the combined error independently of the derivative sign.
