# A two-phase Arrhenius conductor need not have a single dominance temperature

Author-checked continuum theory, not independently reviewed or measured. [Microstructural impacts on ionic conductivity of oxide solid electrolytes from a combined atomistic-mesoscale approach (npj Computational Materials, 2021)](https://doi.org/10.1038/s41524-021-00681-8) distinguishes an equal-intrinsic-conductivity temperature and a numerically extracted crossover temperature for their LLZO morphologies. We test a distinct universal mathematical question: can the phase that dissipates the larger share of energy reverse repeatedly as temperature varies? Their fitted crossover statistic is not assumed identical to our local derivative criterion, and our ideal geometries are not claims about their samples.

## Definition and geometric interpretation

Fix a two-phase periodic scalar continuum, load e a unit coordinate direction, phase-1 conductivity normalized to 1 and phase-2 conductivity to x>0. Write k(x) for the directional homogenized conductivity and f for phase-2 volume fraction. Under its optimal electric field E_x, stationarity differentiates the quadratic cell minimum:

    k'(x) = ∫_(phase 2) |E_x|²,
    w(x) = x k'(x)/k(x).

Thus w is the phase-2 share of total power (not a count of trajectories), in [0,1]. If both intrinsic conductivities have Arrhenius laws in the same variable u=1/(k_B T), after factoring any common prefactor such as T^(-1), their apparent activation energy is exactly E_1+(E_2−E_1)w(x(u)). A power-dominance switch is a sign change of G(x)=2 x k'(x)−k(x). At equal intrinsic conductivity x=1 the cell field is uniform, so k(1)=1 and w(1)=f. Equality of intrinsic conductivities alone does not imply equal phase power.

For every open positive contrast interval and every integer M, there is an actual periodic two-phase ideal geometry of volume fraction f=1/2, with both phases winding parallel to the load, for which at least M power-dominance switches occur in that interval. The construction can make the differences very small; it does not provide a uniform margin, minimum feature size or a claim of laboratory observability. When f differs from 1/2, a compact band instead has the uniform bound below.

## Three explicit switches and their finite realization

An ideal parallel combination of pure-phase stripes and a fine serial laminate gives

    k_*(x) = (5/43)[4+x+18 x/(x+4)].

The weights of phase-1 stripe, phase-2 stripe, and serial stripe are respectively 20/43, 5/43 and 18/43; the serial stripe has phase-2 fraction 4/5. Multiplying G_*(x) by (43/5)(x+4)² gives (x−2)(x−4)(x−8). Hence strict signs at x=1,3,6,12 alternate three times. If one merely substitutes the 2021 paper's illustrative two intrinsic diffusivity laws (prefactors 3.72e−4 and 10 in the same units, activation energies .28 and .52 eV), those three *ideal-curve* ratios correspond to roughly 293, 316 and 343 K. This is not a prediction for their geometry. Actual finite stripes can reproduce the strict signs, i.e. yield crossings inside the three brackets, not necessarily at the limit roots.

Here is a direct continuum justification for any finite positive such combination: a parallel stripe of relative width ω_j containing a series laminate normal to e has directional harmonic conductivity H_j(x). Normalize the combination to k_*(1)=1, making these ω_j sum to one. Place the stripes normal to a perpendicular coordinate. In each mixed stripe use N complete thin laminate periods along e. For every N, the field J=H_j(x)e in stripe j is divergence-free (normal flux across stripe faces zero), so the complementary inequality gives k_N≥Σ ω_j H_j. For the reverse bound, the periodic series potential corrector in that stripe has amplitude O(1/N) and bounded gradient locally uniformly in x. Multiply it by a transversal cutoff that drops to zero across layers of width O(1/N) beside stripe edges, giving a global periodic trial. Its cost on the cutoff layers is O(1/N), while the other stripe interiors attain the one-dimensional harmonic energy. Thus k_N→k_* uniformly on compact subsets of x>0. All k_N are differentiable concave functions (infima of affine energy functions); comparison with neighboring secant slopes gives uniform convergence of k_N' on compact subintervals because k_* is smooth. Therefore strict signs transfer to finite N. The pure stripes provide actual winding in the e direction for both phases; no claim is made in transverse directions.

## Arbitrarily many switches at exactly half volume

Start with the identity

    sqrt(x) = (1/π) ∫₀^∞ [x/(x+s)] s^(-1/2) ds.

It follows by the substitution s=x t²; its function G is identically zero. Choose any M+1 distinct positive contrast test points, in increasing order strictly inside the desired interval and not equal to 1; add the point 1 as a constraint. For each point x_i the kernel of G as a functional of the mixing density is

    K_i(s) = x_i(s−x_i)/(x_i+s)².

These functions are linearly independent: as rational functions of s, the double pole at −x_i is unique to K_i and has nonzero coefficient. Hence one can select the same number of distinct positive s nodes whose evaluation vectors are independent, and small disjoint neighborhoods of those nodes whose averages against the positive reference density remain independent. Perturb the density on those neighborhoods by small bounded relative weights, solving the finite linear system to give prescribed small strict alternating values of G at the test points and G(1)=0. The weights can be kept smaller than one in absolute value, preserving positivity. Both the trace and derivative calculations at the finite set are justified by integrable kernels at s=0 and ∞.

Truncate the two tails and discretize the remaining positive integrals at the finitely many evaluation kernels using positive weights. This approximates G at all points, hence preserves the strict signs; the residual at 1 can be made arbitrarily small. Add strictly positive constant and linear terms α+β x, with β−α cancelling that residual exactly and with both coefficients small enough not to affect any sign. Normalize the response by its positive value at 1. The resulting k_*(x) is a positive mixture of pure stripes and functions (1+s)x/(x+s), each a harmonic series laminate with phase-2 fraction s/(1+s). Its fixed total phase-2 fraction is k_*'(1)=1/2 exactly (the equality holds separately for each stripe). Finitely many full periods in every mixed stripe leave the fractions exactly unchanged. The previous continuum construction now realizes the M sign transitions in finite geometry. Analyticity in x>0 makes the crossings genuine; the field in pure stripes also implies both phase types have longitudinal winding.

## Quantitative limit away from half volume

For any fixed measurable periodic two-phase geometry with f≠1/2, and any compact positive interval [A,B], define

    r = max_{x in [A,B]} |(sqrt(x)−1)/(sqrt(x)+1)|,
    D_R = 1 + 2(1+R²)/(1−R²),       r<R<1.

For r>0 the number of distinct dominance zeros in the band is at most

    log(D_R/|2 f−1|) / log(R/r).

This is a conservative geometric bound; if the band consists only of x=1 there are no zeros.

To prove it, extend x to the slit plane C minus (−∞,0]. Rotation of the complex coefficient form by −arg(x)/2 gives strict coercivity locally uniformly, so the cell solution and k are holomorphic. In the tested cell weak equation one may pair with the conjugate of the corrector: k(x)=∫ a(x)|E_x|² for the complex solution (the equality uses the vanishing corrector term in the weak equation). Thus k lies in the closed sector spanned by 1 and x, is nonzero, and admits its principal square root. Put w=sqrt(x), Re w>0. The function sqrt(k(w²)) maps the right half-plane to itself. By the Schwarz–Pick derivative inequality on that half-plane,

    |x k'(x)/k(x)| ≤ |w|/Re w.

Under z=(w−1)/(w+1), the latter is |1−z²|/(1−|z|²). Therefore the analytic function 2x k'(x)/k(x)−1 is bounded by D_R on |z|≤R, with value 2f−1 at z=0. Jensen's formula yields the count (take a limiting circle if a zero is exactly on the chosen radius). The proof does not impose any shape or scale, and does not bound switch margins or likely experimental variability.

Replay: python3 check.py verifies the cubic sign identity exactly and reports the illustrative ideal temperatures plus one sample zero-count bound. It is not an atomistic, microstructure, or thermal test of the LLZO paper.
