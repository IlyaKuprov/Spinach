# kernel/cache/sle_xlk.m

The Hermitian diffusion generator contains a multiplicative term in addition to free body-fixed diffusion. For reduced energy u, it contracts the molecular diffusion tensor with (Rⱼu)(Rₖu)/4 − RⱼRₖu/2, where R denotes angular differentiation. The product term couples potential ranks through Wigner 3j symbols, so the required order is twice the highest potential rank.

`sle_xlk(pot_order,pot_rank,pot_proj,pot_coef,tau_c)` accepts matching row vectors of L, K and c in the gridfree convention and a positive scalar or symmetric positive-definite 3×3 correlation time in seconds. Output cell n contains coefficients in inverse seconds at L=2(n−1), indexed by L+1−K. Negative projections follow from reality. Tilt is applied by gridfree, so a tilt sweep reuses the same coefficients. Tables are cached by order and coefficient sets by order, sorted terms and diffusion tensor in kernel/cache.

The cache key stores rank and projection alongside the potential strengths without allowing integer labels to round fractional coefficients. Single-precision potential strengths can be used directly.

The shared Wigner table uses array dimensions for its rank bounds, independently of which precision first populates the cache.
