# Three low-frequency second-harmonic probes separate the alias despite local nonlinear nuisance

Author self-check; exact limited model, no experiment, fitted parameter claim, independent review, or priority. Builds on the [linear alias and nonlinear transfer](../bounded-diffusion-nonlinear-geometry-identification/README.md), with the general background in [Kirk et al.](https://arxiv.org/abs/2209.03961). The geometry pair is fixed: equal active areas of small spheres (S) and slab (L) versus twice that area of large spheres (B). All common linear parameters remain fixed. Unlike the previous simplest result, the quadratic static potential-to-concentration conversion and derivative of diffusivity are permitted to differ between the three populations.

Use dimensionless length unit the small radius R, time R²/D0, and normalize flux by the equal area times D0/R. For population j∈{S,L,B}, let κ_j be the real second-order imposed boundary-concentration coefficient and α_j=D1_j/D0 in the shared concentration coordinate. Each weak second harmonic per unit active area is κ_j Q_j(2s)+α_j G_j(s), where G_j is the unit nonlinear-diffusivity transfer from the previous note. There is no other interfacial nonlinearity, kinetic parameter, or uncalibrated first-order conversion. Common κ gives the same contribution to both specimens because their complete linear admittances match.

**Result.** If the first five low-s coefficients of the second-harmonic contrast agree, then all three α_j are zero and κ_S=κ_L=κ_B. Thus no nonzero local diffusivity derivative can preserve the full spectral alias under these particular unknown quadratic boundary offsets. Moreover three distinct sufficiently low complex-frequency readings with fixed distinct positive frequency ratios suffice to prove separation. Two readings in that low-frequency setting cannot uniformly rule out a nonzero α-vector under unrestricted signed real nuisance coefficients (the derivatives may be small enough to preserve positive diffusivity locally).

## Exact finite coefficient certificate

Let θ=(κ_S−κ_B,κ_L−κ_B,α_S,α_L,α_B). Expanding the mixed-minus-big contrast through s^5 gives coefficient vector M θ, with rows indexed by exponent k=1,...,5 and columns ordered as θ. An exact determinant certificate is

    det M = −137101312 / 25633724484375 ≠ 0.

To reproduce without trusting symbolic manipulation: in each normalized unit radial coordinate u on [0,1], with shape dimension j=1 for slab or j=3 for sphere and normalized radius r=1 or 2, the positive-D0 inverse Dirichlet Laplacian applied to u^(2k) is

    r² (u^(2k+2)−1)/[(2k+2)(2k+j)].

The function has zero active-boundary value and the proper symmetry at u=0; the volume integral divided by active area of u^(2k) is r/(2k+j). Iterate this inverse to get the series U_s and compute the coefficient of G_j=(1/2)Q_j(2s)−s∫U_(2s)U_s² by convolution. The rational checker computes the entire matrix and determinant. When only one common α≠0 is present, the contrast begins at s^4 as previously derived; allowing different α and κ can shift lower coefficients or cancel them, but not all five.

## Three complex readings; why the low-band limit is delicate

At s=i h t_j, t_j>0 fixed and distinct, each contrast is one pair of real and imaginary data. Use the three imaginary components and any two of the real components. At leading order, imaginary rows mix the coefficients of s,s³,s⁵ by a Vandermonde in t_j² times nonzero t_j factors; real rows mix s²,s⁴ by a two-point Vandermonde and nonzero t_j² factors. The full real 5-by-5 observation matrix is a fixed invertible block Vandermonde times diag(h,h²,h³,h⁴,h⁵) times M, plus O(h⁶) in each entry (analytic expansion), after consistent indexing. The determinant is nonzero at all sufficiently small positive h; the inverse amplification can be as large in order as h^(-5), and the bound ||θ||≤C h^(-5)||contrast|| is conditional and not an experimental sensitivity claim. Analytic equality at those readings therefore forces θ=0.

With only two complex readings, at most four real constraints leave a nonzero direction in the five-dimensional nuisance space. For sufficiently small frequencies, the two κ-difference columns alone are independent already in a single complete response: their first imaginary and first real coefficient rows have determinant −32/45 before the powers of h and the imaginary-axis sign convention. Hence any nonzero null direction has at least one α_j≠0. Scaling that direction preserves positivity of the diffusivity near equilibrium. This is an exact dimensional obstruction for the specified low-frequency probe class, not a bound for all alternative experiments or additional physics.

Run `python3 check.py | cmp - replay.txt`. All coefficients and ranks used here are checked in exact fractions.
