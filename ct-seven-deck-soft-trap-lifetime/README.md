# Exact seven-point sphere materials with different mean and long-time reaction survival

Research draft, author-side checked. Two 67%-solid, separated sphere media share the entire oriented phase words through seven points, phase volume, radius list and open pore connectivity, yet have different **mean survival times and slowest decay rates** for diffusion with finite volumetric killing in the solid. At any fixed D_0>0 and finite kappa>0, their differences have a definite sign and size comparable to eps^24 delta^{-7}, in the ordered small-ball construction below (first take sufficiently small slot spacing delta, then choose sufficiently small radius eps). The positive-real Laplace response has the same strict sign on any prescribed compact s interval. This goes beyond [an exponential short-time separator](../ct-seven-deck-reactive-survival/README.md), which alone did not imply a mean or a long-time separation. These are two-phase **uniform-diffusivity, volumetric reaction** models, not Robin pore-wall rates, hard-trap mean results, or laboratory catalyst yields.

## Geometry and notation

Use the eight-slot CRT layout of the [67% sphere parent](../ct-spherical-seven-deck-67pct/README.md): detector/carrier pairs, finite 1080 macrocells, delta=1/(6M) between the eight potential local slots, full local eight set in A exactly once, never in B. Each active slot is a radius-eps ball, with the same count 2592 in each specimen. A common, fine-grid-periodic sphere background outside clear cylinders is chosen and adjusted with eps to preserve exactly .67 solid volume in both. Its solid volume is bounded below by .66 for all sufficiently small eps. The construction gives the same center-deck matches through seven, and after adding the common fine-periodic background the same full continuum phase words through seven. The parameters M and eps are fixed when the differential operator is evaluated, not physical limiting variables in its definition. Other macrocells are a uniformly positive distance apart for large M (including across torus seams).

Let H_0=−D_0 Delta+kappa V_bg, and H_i=H_0+q_i with q_i=kappa times the indicator of its varied balls. The heat response to a uniform start and its Laplace transform are
\[
 S_i(t)=\langle 1,e^{-tH_i}1\rangle,\qquad
 R_i(s)=\langle 1,(H_i+s)^{-1}1\rangle.
\]
At s=0 this is the mean lifetime of a Brownian tracer killed at finite volumetric rate, by Feynman–Kac and integration. The torus has volume one.

## Uniform reference estimates

There is a coercivity bound for H_0 uniform in M and eps at fixed kappa,D_0. Indeed the mean of any function is controlled by its squared norm on the background solid of volume >=.66 plus the squared norm of its mean-zero part; the latter is controlled by the torus Poincaré inequality. In particular there is a positive lower bound on the lowest reference eigenvalue lambda_0. Its normalized ground state phi may be taken strictly positive and is invariant under the fine catalog shifts. Positivity and uniform upper/lower bounds follow directly by the heat semigroup at time one: its kernel is between e^{-kappa} times the free heat kernel and the free kernel; the free torus kernel at this time is bounded above and strictly below. Use the ground-state eigenfunction identity and normalization. The ground-state transform gives quadratic form D_0 integral phi² |∇f|² above lambda_0, so the weighted Poincaré inequality gives a uniform complementary gap, using the same bounds on phi.

We use two resolvent families G: the unprojected G_s=(H_0+s)^{-1}, 0≤s≤S fixed compact; and the reduced inverse G_l=Q[(H_0−lambda_0−l)|_{ran Q}]^{-1}Q with Q=I−|phi><phi| and 0≤l≤l_* smaller than half the uniform gap. Their kernels, at nearby points and unit torus lift, are
\[
 G(x,y)=(4\pi D_0 |x-y|)^{-1}+O(1)
\]
uniformly in the chosen geometries and spectral parameter ranges; at a fixed separation they are bounded. To prove this, integrate the appropriate heat kernels over 0<t<1 and t>=1. In short time, domination between e^{-kappa t} p_free and p_free, plus the bounded spectral shift and any bounded rank-one subtraction, gives an error bounded by O(t p_free)+O(1); its time integral is bounded in dimension three since p_free<=C t^-3/2. Integrating the free heat singularity gives the stated Newton term up to a uniform bounded torus correction. For the long-time part use uniform coercivity or the reduced spectral gap and uniform L²-to-L-infinity heat smoothing at fixed time by kernel domination. This also shows the required bounds for the full resolvent even without differentiability of the solid indicator. The endpoint field for G_s is g_s=G_s1, bounded uniformly above and strictly below on the compact s interval; the lower bound is at least 1/(kappa+s) by positive semigroup comparison. The endpoint field for the reduced inverse is phi.

## The first geometrically exposed chain is the eighth

For either reference kernel define B_i=q_i^{1/2}G q_i^{1/2} on its varied balls, w_i=q_i^{1/2}g with the appropriate endpoint field, and P_{i,m}=<w_i,B_i^{m−1}w_i>. These chains can be expanded in ordered assignments of ball labels to the m vertices. Each assignment that uses at most seven distinct labels cancels in the A−B comparison: fix its pattern of repetitions and sum over ordered distinct center tuples; the reference kernels and endpoint fields are invariant under the fine shifts, and the center deck gives equal multiplicities. This is cancellation at fixed spectral parameter, including all intraball integrations. No truncation of the background spectrum or small-contrast expansion in kappa is used.

At any fixed spacing delta the intraball operator block of B_i has norm O(eps²) by the integral of |x−y|^-1 over a ball. Interball blocks are O_M(eps³), by their finite separation, with bound C eps³/delta for near sites and C eps³ for different macrocells. The two endpoint norms jointly cost O(eps³) per path, and there are a fixed finite number of ball indices. Consequently among chains visiting at least eight distinct centers, m≥9 terms sum absolutely with bound O_M(eps^26) once eps sufficiently small: seven interball edges already cost eps^21 and all remaining edges contribute at least eps² each. This applies to the convergent Neumann tails since ||B_i||=O_M(eps²).

For m=8 the surviving chains use eight distinct centers. There is exactly one full local set in A and none in B. Every one of its ordered Newton paths is positive for sufficiently small delta, uniformly as eps tends to zero, because nearby distinct-ball kernels are a positive 1/distance term plus a bounded error and endpoints have positive lower bounds. Its total contribution is comparable to eps^24 delta^-7, with constants at fixed spectral range and material rates. In the pure point Newton normalization the sum of its dimensionless axial weights over all orderings is 3033594247/13608000, computed by the exact checker. Every other assignment (A or B) has at least one intercell link, and there are uniformly finitely many centers. Their absolute sum is O(eps^24 delta^-6). First choose M large enough to dominate this term and then choose eps small enough to dominate the radii tail; no simultaneous unspecified limit is needed. Thus P_{A,8}−P_{B,8} has a positive leading contribution of the stated size in both reference problems. The argument uses only uniform reference bounds, so small common radius adjustments to enforce volume do not alter the conclusion.

## Mean and lowest decay rate

For the unprojected resolvent the exact Woodbury identity (or its convergent Neumann expansion on the small supports) gives
\[
 R_i(s)=R_0(s)+\sum_{m\ge1}(-1)^m P_{i,m}.
\]
The eighth term has plus sign and dominates all differences. Hence R_A(s)−R_B(s)>0, comparable to eps^24 delta^-7 uniformly for s on the chosen compact interval. In particular mean survival differs strictly. The constants and choice of M may depend on the chosen upper S; we do not claim one choice covers unbounded s by this proof.

For the lowest eigenvalue write lambda_i=lambda_0+l_i. Min–max and the reference ground trial give 0≤l_i≤<phi,q_i phi>=O(eps³). The scalar Feshbach equation at l=l_i is l=F_i(l), with
\[
 F_i(l)=\langle \phi,q_i\phi\rangle-
 \langle Qq_i\phi,(Q(H_0-\lambda_0-l+q_i)Q)^{-1}Qq_i\phi\rangle .
\]
Here the inverse is on the Q subspace just described. Expanding its positive perturbation from G_l gives F_i(l)=Σ_{m≥1}(-1)^{m−1}P_{i,m}; thus the eighth contributes **minus** sign and F_A-F_B is strictly negative over the small l range, with the same magnitude bound. Moreover F_i is nonincreasing in l by resolvent differentiation, with |F_i'|=O(eps³) from the uniform gap and ||q_i phi||²=O(eps³). The increasing function l−F_i(l) therefore has its zero earlier for A, and the difference lambda_B−lambda_A is comparable to eps^24 delta^-7. The ground projection has strictly positive overlap with the uniform start, so this is a genuine distinct slowest survival decay, not merely a hidden eigenvalue orthogonal to the measurement. It is compatible with the exponentially small early-time difference and does not prove pointwise ordering at all intermediate times.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
