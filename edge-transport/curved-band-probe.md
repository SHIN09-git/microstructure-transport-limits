# Curved reference bands: from independently certified rolling radii to tensor uncertainty

Research draft, not peer reviewed. The [flat rolling-band probe](rolling-band-probe.md) derives graph structure from reference-band localization and two-sided tangent balls. Here an embedded curved reference interface works as well with explicit curvature terms. A thin enough **previously certified** reference band plus matching outside phase labels and a true-interface rolling radius imply a unique normal graph. Sparse registered signed heights then yield a contrast-independent effective tensor interval, now including explicit tangential curvature and normal-shear contributions. This does not infer localization, phase labels, feature radius, calibration, or scan coverage from the height probes.

## 1. Normals from signed-distance geometry

Let Σ be a closed oriented C³ reference interface in the unit torus, with an embedded tubular neighborhood of radius R0 below the local Euclidean injectivity scale. For n0 the reference normal pointing into the positive reference phase, write d for signed distance to Σ, positive in that phase. The reference shape operator S=Dn0 has norm at most k0=1/R0, and let k1 bound its intrinsic covariant derivative. Assume every actual interface point is within |d|≤b0<R0, with actual phase labels known to match the reference off this entire band. The actual C² surface has a two-sided rolling ball radius ρ below the injectivity scale. For a point p on the actual interface let n point into its positive-labeled phase and ν=∇d(p). Choose r≤ρ and with b0+2r<R0; smaller tangent balls fit inside the original ones. In the region |d|≤b0+2r the signed-distance Hessian has norm at most k=1/(R0−b0−2r), from the normal-tube derivative formula. Require kr<1.

The points q_+=p+r(n−ν) and q_−=p−r(n−ν) are respectively on the upper-label and lower-label tangent ball boundaries. Because the ball interiors cannot enter the region outside the reference band with the opposite actual label, d(q_+)≥−b0 and d(q_−)≤b0, also if a boundary point is reached by a limit from the corresponding ball interior. Along either straight segment p→q the signed-distance function stays in the stated tube since segment length ≤2r. Taylor and |n−ν|²=2(1−n·ν) give
    d(q_+) ≤ d(p) − r(1−kr)(1−n·ν),
    d(q_−) ≥ d(p) + r(1−kr)(1−n·ν).
Hence n·ν≥c=1−b0/[r(1−kr)]. If c>0, the actual interface is globally a single normal graph p_ref+u(p_ref)n0 at each reference component. Indeed for every normal fiber the crossings are transverse, oriented identically and finite by compactness; the signs on the two collar boundaries demand exactly one. This step is the curved analogue of the flat rolling-ball result and cannot be obtained from an unsigned Hausdorff band without outside phase labels. A useful reference on the geometric properties of reach is [Boissonnat–Lieutier–Wintraecken](https://doi.org/10.4230/LIPIcs.SoCG.2018.10).

## 2. Get an a priori graph Hessian and refine it with sparse heights

Put s0=1+b0 k0 and G0=s0 sqrt(c^(-2)−1). The graph tangency condition for (I+uS)w+du(w)n0, with |w|=1, gives |∇Σu|≤G0, by the actual/reference normal angle bound above. Use a unit-speed reference geodesic with initial tangent w. With F(p)=p+u(p)n0(p), its second derivative along the geodesic has normal coefficient u''−⟨Sw,w⟩−u|Sw|² and tangent part 2u'Sw+u(∇_w S)w. This follows by differentiating twice and using the reference Christoffel/metric connection along the geodesic. Actual shape curvature magnitude is at most 1/ρ from its two rolling balls. Therefore the actual normal component of F'' has magnitude at most |F'|²/ρ. Separating the part parallel to n0 and using n·n0≥c gives the following usable covariant Hessian bound:
    M = k0+b0 k0²
        + [(s0²+G0²)/ρ + sqrt(1−c²)(2G0 k0 + b0 k1)]/c.
The term in k1 is necessary in this argument, even though a sphere example has k1=0.

Probe signed height at an intrinsic h-net of the reference charts or components, with uniform absolute error ε, greatest observed absolute height Hobs. By a shortest geodesic out of an extremum of |u|, followed by the complete positive-gradient geodesic Taylor argument,
    D = min(b0,Hobs+ε+Mh²/2),
    G = min(G0,2√(MD))
bound the actual height and slope. These arguments need only a compact reference and the covariant Hessian estimate. Exact binary label bisection along the known ray can read signed heights under the same ideal assumptions as the flat note, but it does not verify the global rolling/band priors.

## 3. Curvature times shear in the energy bound

Choose 0<L<R0 and use the normal-coordinate displacement t→t+χ(t)u, with χ=(1−|t|/L)_+. Require a=D/L<1; phase labels are then preserved and the global mapping is periodic and bi-Lipschitz. In the ambient orthonormal basis consisting of the reference normal and its tangent plane, input and output share the reference foot p and this tangent plane. The derivative is the product of a block diagonal scaling diag(1,T) and the same lower-dimensional shear block as in the flat note (in normal-first order):
    shear = [[α,b],[0,I]], with α=1+χ' u and b=χ ∇Σu (I+tS)^(-1);
    T=(I+(t+χu)S)(I+tS)^(-1).
These factors are well defined since the shifted coordinate remains in the same tube and the collar ends are fixed. The ratio χ/(1−|t|k0) is ≤1, so |b|≤G and the two tangential eigenvalues of T lie in [1−λ,1+λ], where λ=D k0<1. The transformed energy matrix of the shear lies between 1/Λ and Λ as in the flat case: set z=(1−a)+(1+G²)/(1−a) and Λ=(z+sqrt(z²−4))/2. For the block diagonal scaling its energy eigenvalues are t1t2,t2/t1,t1/t2. They are contained in [(1−λ)²,(1+λ)/(1−λ)]. For a product map these separate scalar energy bounds multiply by congruence and determinant factorization. Thus
    ((1−λ)²/Λ) K0 ⪯ K ⪯ [Λ(1+λ)/(1−λ)] K0.
The imposed mean fields are unchanged under periodic composition; variational minimization proves the Loewner sense. Neither transform uses an upper restriction on the constituent ratio besides both conductivities being positive. As curvature tends to zero the additional scaling factors tend to one.

## 4. Spherical calibration

For example take a reference sphere radius R0=.15, k1=0, actual rolling radius ρ=.04, band half-width b0=.001, r=(R0−b0)/4≤ρ, L=.06, h=.0005, Hobs=0 and ε=10^(-6), in period units. Rounding safely upward gives M<38.3, Λ<1.031; the factors are better than [0.9698,1.0311] and the width multiplier is below 1.064. This is a favorable observation example, not a sphere scan or a certification that its boundary is localized in an actual imager. Only the mathematics of the bounding inputs and exact numerical example is verified. Run python3 -B curved_band_probe_check.py.
