# Exact isotropic 2D design transition: a second coating can maximize slower viscoelastic memory

Author-checked research note; not peer reviewed. Quasistatic scalar/antiplane two-phase composites, isotropic in two dimensions. Both phases have relaxed modulus 1, the same intrinsic rate r, and local positive relaxation amplitudes 0<a<b. Let f∈(0,1) be the fraction of the low-amplitude phase a. The objective is **total effective spectral mass below r**. This completes the upper optimum beyond the sufficient condition in the [previous isotropic note](../isotropic-viscoelastic-slower-memory-bounds/README.md).

Define κ=1−f, α₀=(b−a)/(b+a), α₁=(b−a)/(2+b+a), and D_j(q)=1−κ α_j−q α_j². For 0≤q≤f set

    V(q)=(1+a) [1−qα₁²+κ α₁]/D₁(q)
            − a [1−qα₀²+κ α₀]/D₀(q) − 1.

Then the sharp maximum is max_{0≤q≤f} V(q), and is attained by a **two-shell coated-disk assemblage**. Its core is the low-amplitude phase, first coating high, and outer coating low. The inner core area fraction is q and the fraction of the inner coated disk within the outer coated disk is p=(1−f)/(1−q).

Put U=√(1+a) α₁^{3/2}, W=√a α₀^{3/2}. If U D₀(0)≤W D₁(0) the maximum is the ordinary one-shell coated disk q=0. Otherwise there is a unique interior maximum at

    q* = [U D₀(0)−W D₁(0)]/[U α₀²−W α₁²].

This genuinely improves on both one-shell assemblages at sufficiently high contrast. Coated-disk realizability as a general framework is classical; see [Milton and Putinar](https://www.sciencedirect.com/science/article/pii/S0723086922000822). The result here is the objective-specific reduction to at most two shells and its explicit transition.

### Optimization proof

Let h(z) be the normalized isotropic effective scalar conductivity for phase moduli (z,1). It is complete Bernstein in z by the classical contrast Stieltjes representation, normalized h(1)=1, with h′(1)=f. Planar reciprocal duality gives h(z)h(1/z)=1. By the [canonical logarithm representation of complete Bernstein functions](https://doi.org/10.1515/9783110269338),

    log h(z)=∫₀∞ [ 1/(1+u)−1/(z+u) ] η(u) du,   0≤η≤1.

Cut phases and reciprocal duality give η(u)=η(1/u) almost everywhere. Pair u and 1/u, and change variables v=(1−u)/(1+u) on 0<u<1. For z∈(0,1), α=(1−z)/(1+z), the result is

    log h(z)=−2α ∫₀¹ θ(v)/(1−α²v²) dv,      0≤θ≤1, ∫₀¹θ=f,

where the mass constraint follows from h′(1). Thus optimizing over all such θ relaxes the geometric design constraints, and is sufficient if a maximizing response is physically realized.

The slower mass equals (1+b)h((1+a)/(1+b))−b h(a/b)−1 by the static gap identity. Its derivative with respect to θ(v), at a maximizing θ, is

    K(v)=A/(1−α₀² v²)−B/(1−α₁² v²),

with A,B>0 depending on that maximizing h. The derivative of K in y=v² changes sign at most once, and only from negative to positive, because the ratio of its positive and negative derivative terms is strictly increasing in y. Consequently its largest-value sets lie at the two ends of [0,1]. A maximizer exists by weak-* compactness of the relaxed admissible θ and continuity in the two kernel integrals. The first variation forces it to maximize the linear functional with weight K at fixed mass; the elementary fill-largest-values rule then gives θ=1 on [0,l]∪[1-f+l,1] and zero elsewhere, for some l∈[0,f]. There is no nontrivial plateau since α₀>α₁. This is necessary for a global maximum, not merely a local stationary design.

Integrating that θ exactly gives

    h(z)= z [1+α(1-f+l)]/[1−α(1-f+l)] × [1−α l]/[1+α l]
         = z [1−qα²+κ α]/[1−qα²−κ α],     q=l(1−f+l).

The parameter q fills [0,f]. The standard coated-disk map at shell modulus k and core area ratio γ is T_{k,γ}(x)=k[(1+γ)x+(1−γ)k]/[(1−γ)x+(1+γ)k]. Applying T_{z,p}(T_{1,q}(z)) gives exactly the preceding expression with p=(1−f)/(1−q); its total low-phase volume is 1−p+p q=f. Thus the relaxed maximum is attained by a specific positive isotropic assemblage with at most two shells, in the usual coated-disk closure. No arbitrary θ realization is needed. Finally V′ has the sign of U D₀−W D₁; D₀/D₁ strictly decreases in q. The endpoint q=f is the sharp minimum already shown by the strict Jensen inequality (and q=0 gives a strictly larger value). This proves the transition and the interior root formula.

### Exact strict improvement example

For a=1,b=20,f=1/2, q=1/4 (not quite optimal) gives V=709004/533005≈1.33020, above both one-shell values 722/621≈1.16264 and 722/3965≈0.18209. The maximum is at q*≈0.27080 with slower mass ≈1.33246. These are effective quasistatic material-model masses at exact fixed fraction, not measured damping or a finite manufacturing recipe.

Replay: python3 check.py | cmp - replay.txt.
