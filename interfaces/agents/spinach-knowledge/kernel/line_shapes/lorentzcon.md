# kernel/line_shapes/lorentzcon.m

- MATLAB source: [kernel/line_shapes/lorentzcon.m](https://github.com/IlyaKuprov/Spinach/blob/main/kernel/line_shapes/lorentzcon.m)
- Existing Wiki: [lorentzcon.m](https://spindynamics.org/wiki/index.php?title=lorentzcon.m)
- Signature: `y=lorentzcon(offs,ampl,fwhm,x)`

## Meaning and equation

The routine returns a Lorentzian, or its convolution with a normalised boxcar or triangular distribution. Let `gamma=fwhm/2`; the unit-area kernel centred at zero is `L(u)=gamma/(pi*(u^2+gamma^2))`.

- One offset `q`: `y(x)=ampl*L(x-q)`.
- Two sorted offsets `a<b`: they define a uniform density `B(t)=1/(b-a)` on `[a,b]`; `y(x)=ampl*integral(B(t)*L(x-t),t=a..b)`. This is the source's Lorentzian-boxcar convolution.
- Three distinct sorted offsets `a<b<c`: they define the unit-area triangular density `T(t)=2*(t-a)/((b-a)*(c-a))` on `[a,b]`, `T(t)=2*(c-t)/((c-b)*(c-a))` on `(b,c]`, and zero elsewhere; `y(x)=ampl*integral(T(t)*L(x-t),t=a..c)`.

The coincidence tolerance is `sqrt(eps)*gamma`, independent of the coordinate origin. If the full span of two or three offsets is at most this tolerance, the result is a Lorentzian centred at their mean. For a triangle with span above this tolerance but no larger than `eps^(1/4)*gamma`, a second-order expansion about its centroid adds half the triangular variance times the second derivative of the Lorentzian. This avoids the inverse-square amplification of roundoff in the closed form: with relative span `h`, the roundoff scale `eps/h^2` reaches `sqrt(eps)` at the switch, while the omitted terms are of order `h^3` or smaller. For wider triangles, an adjacent pair within tolerance is replaced by its mean for the right-angle-triangle convolution (the lower pair takes precedence). Since each kernel is unit area, the line-shape area is `ampl`.

## Inputs and units

- `offs` - one, two, or three finite real numeric values.
- `ampl` - finite real numeric scalar multiplier.
- `fwhm` - finite positive real numeric scalar full width at half maximum.
- `x` - finite real numeric array of any dimension.

The offsets, `x`, and `fwhm` must share the same coordinate units. The function does not convert between Hz and angular frequency; choose and use one convention consistently. For dimensionless `ampl`, `y` has reciprocal-coordinate units. The source converts the offsets, amplitude, and width to double precision and converts integer `x` to double before evaluation.

## Output

- `y` - values with the same size as `x` (integer `x` is promoted to double by the source).
