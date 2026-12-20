# Predicting affine transport from porosity, straight-through area and one extra observation

A positive prediction result for the [affine-only separator geometry](../separator-affine-transport-envelope/README.md), with author-side checks. The abstract spectral representation uses classical resolvent methods for composite conductivity, in the spirit of [Bergman](https://doi.org/10.1016/0370-1573(78)90009-1). Here the varying parameter is a geometric affine thickness change, not phase contrast. No estimate is claimed when the compression changes phase labels, wetting or liquid properties.

## A sharp improvement from the pore-area budget

Let F(t)=K_z(sqrt t) for the same through-plane experiment, where t is the squared affine thickness factor. Let H=F(0+) be the columnwise harmonic mean from the preceding note, A the volume average of local scalar conductivity, and (Q=F(1)−H). For an insulating solid and uniform pore liquid σ, A=σ porosity and H=σ times the straight-through area fraction. Then for 0<t≤1,
     
     F(t) ≥ H + [t Q]/[1−(1−t) Q/(A−H)] .
     
If A=H or Q=0 the natural bound is F(t)≥H (in the latter case F(t)=H throughout 0<t≤1). This exceeds the earlier linear interpolation H+tQ whenever t<1 and Q>0. It is an optimal lower bound over morphology families with these three summaries, in the closure sense described below. A baseline effective reading plus two inexpensive image summaries are enough to apply it in the ideal geometry.

## Geometric resolvent and positive measure

Work in the Hilbert subspace formed by the L² closure of weighted gradients (sqrt a 
ablaphi), with the relevant potential boundary conditions (periodic, or zero at the slab electrodes). For the zero-transverse-current periodic definition also include weighted constant transverse gradients, which are free in that experiment. Write T for vertical projection compressed to that Hilbert subspace: a self-adjoint positive contraction. Let f be the orthogonal projection of (sqrt a e_z) onto the subspace. The quadratic minimization gives
     
     F(t) = A − ⟨f,[T+t(I−T)]^−1 f⟩ .
     
This holds also for degenerate a≥0 since t>0 makes the displayed operator uniformly positive on the weighted subspace. The forcing has no horizontal component; when the free transverse macro gradient is allowed, its rescaling does not restrict the space. With μ the spectral measure of T tested by f and s∈[0,1], finiteness and nonnegativity of H imply (int s^{-1}dμ(s)<∞) by monotone convergence as t↓0, and no atom at zero. Subtract the t=0 expression, discard the s=1 contribution and use p=s/(1−s). Then
     
     F(t)=H+∫ t/(t+p) dν(p),      dν=dμ(s)/s at 0<s<1,
     ν(total) = F(∞)−H ≤ A−H .
     
This is a positive resistance-scale measure of the geometry; it is not the spectrum of an electrochemical relaxation experiment. F(∞)≤A follows also by the constant gradient trial.

Put y=1/(1+p) and M=ν(total), so (int y,dν=Q). The function t y/[1−(1−t)y] is convex for t≤1. Jensen gives the lower bound with M in place of A−H; replacing by the known larger A−H gives the stated, slightly weaker bound. Both estimates hold with the correct limiting interpretation when the measure is zero.

## A second response reading sharply restricts the whole affine curve

Suppose Q>0, and at some 0<t₀<1 the normalized readout (x_0=[F(t₀)−H]/Q) is known. It lies in [t₀,1]. Under the probability (y,dν/Q), define (X=t₀/[1−(1−t₀)y]); (EX=x₀). For any target t in (0,1],
     
     [F(t)−H]/Q = E Ψ_t(X),
     Ψ_t(x) = t(1−t₀)x / [(t−t₀)x+t₀(1−t)] .
     
For t<t₀ this is convex, so the lower bound is Ψ_t(x₀) and the upper bound is the linear chord (t+(1−t)(x₀−t₀)/(1−t₀)). For t>t₀ it is concave and the order reverses. This follows by differentiating the rational function, and the endpoint values are t and one. Measurement intervals can be propagated by monotonicity. Use the strongest applicable bound here and the porosity-budget bound above; this does not assert that both separate extrema can always be attained simultaneously with all summaries fixed.

## Which bounds are sharp?

A medium composed of tilted conducting laminates in independent parallel chambers has a single-pole through-plane response in each chamber (sigmaphi_f t/(t+p_f)), where (p_f=cot^2(	ext{angle above horizontal})) and (phi_f) is its pore fraction. Separate the chambers by insulating walls in the remaining horizontal coordinate, and add ordinary straight vertical conducting channels to supply H. The integrals then add exactly: each chamber carries independent minimizing potentials, or independent conservative complementary fluxes; neither requires a lateral exchange current. Rational laminate slopes approximate any fixed positive p on periodic cells. For the zero-transverse-current definition pair each tilt with its opposite at equal chamber weight to cancel the mixed tensor entries. For the porosity-budget lower bound take the remaining pore budget A−H in one chamber with (Q/(A−H)=1/(1+p)); adjust chamber volumes/pore fractions, with walls taken arbitrarily thin where needed. This realizes the Jensen equality in the periodic closure, including the endpoints by limiting tilts. The cases A=0 or fully homogeneous medium revert to the trivial exact formula. Actual membrane morphology need not be a laminate.

For the second-reading comparison without a fixed porosity budget, single atoms give the Jensen endpoint and two atoms near X=t₀ and X=1 approximate the chord. Near X=t₀ the required physical mass per normalized unit can be large; those endpoint constructions are sharp in normalized families allowing small enough overall Q, not a promise that the chord is feasible at fixed A,Q,H. With fixed porosity there can be appreciably stronger bounds. Likewise exact spectra do not imply stability of identifying a geometry.

## Replay

Run `python3 check.py | cmp - replay.txt`. It verifies the rational transform, a porosity-budget calculation, and the two-point Jensen/chord range on explicit mixtures. No experimental calibration or material ranking is implied.
