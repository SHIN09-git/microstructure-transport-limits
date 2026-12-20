# Infinite-dimensional passive ambiguity at fixed normal transfer and four plateaux

Author-self-checked mathematical stage. Model: quasistatic frictionless fixed-area homogeneous isotropic half-space. This is not experimental validation, a statement about moving contact, or the first observation that one mechanical response need not determine two viscoelastic functions. The normal kernel and independent lateral observable are classical; see [Fadil, Jelagin and Larsson](https://doi.org/10.1007/s11340-017-0342-7). For passive transforms see [Hanyga](https://arxiv.org/abs/1804.03690). Contrast the [finite-pole classification](../indentation-finite-compliance-classification/README.md): the exact finite-data admissible family can even be a singleton.

Let 0<a<b, ρ≥0 be a compactly supported Lipschitz density on [a,b], positive on some open subinterval, and set M(s)=m+∫s/(s+r) ρ(r)dr. Take m sufficiently large; explicit values appear below. For any λ∈(1/4,1/2) there exists an infinite-dimensional family of strictly positive passive bulk and shear moduli with this exact normal response, and with the same relaxed and instantaneous bulk and shear moduli as the proportional baseline. Both endpoint Poisson ratios equal 1−2λ in (0,1/2). No endpoint deformation amplitude is changed.

Choose a real Lipschitz perturbation h supported in the same band with |h|≤Cρ and ∫h=0. Put

    P(s)=∫ s/(s+r) h(r)dr,
    ξ(s)=λ+εP(s)/M(s),
    G(s)=M(s)ξ(s),    K(s)=M(s)f(ξ(s)),
    f(z)=4z(1−z)/(3(4z−1)).

The scalar identity 4G(3K+G)/(3K+4G)=M holds identically (first on s>0 and then as analytic transforms). P(0)=P(∞)=0, so all four endpoints are exact. Distinct h yield distinct shear transforms, by uniqueness of the Cauchy transform. One can equivalently take h itself small in the sum of the weighted supremum and Lipschitz norms, with ε=1; the zero-mean smooth functions supported in a subinterval where ρ>0 form an infinite-dimensional subspace.

## Analytic passivity, not just positive moduli on the real axis

Both M−m and P are bounded off the cut. For example, write ∫ s/(s+r)ρ=∫ρ−∫rρ/(s+r). For x=−Re s in a bounded enlarged interval around the support, integrate the last term over a fixed symmetric interval around x covering the support. Subtract the value of the extended Lipschitz density rρ at x. The subtracted part has absolute integral bounded by the interval length times the Lipschitz constant. The constant part has absolute integral at most π times the density at x because the odd real part integrates to zero. For x farther away use the distance to support. Thus m large ensures a uniform positive lower bound on |M| and prevents hidden off-cut poles.

On the upper bank s=−r+i0, let I=Im M=πrρ(r). Then |Im P|≤C I and |Im(P/M)|≤C′ I using the off-cut bounds; the latter follows by multiplying by the conjugate of M. ξ stays in a disk about λ separated from 1/4. Since f is real on the real diameter and has bounded derivative there, |Im f(ξ)|≤C″|ε| I (integrate the derivative vertically). Re f(ξ)=f(λ)+O(|ε|)>0, and

    Im K = I Re f(ξ) + Re M Im f(ξ) ≥ [f(λ)−C‴|ε|] I.

For small |ε| this is positive wherever ρ>0. The shear density is λρ+εh. The two functions have real conjugate banks, no other singularities, bounded limits at the cut endpoints, and finite high limits. Deforming the Cauchy contour around the finite cut for K−K(∞) gives K(s)=K(∞)−∫Im K(−r+i0)/(π(s+r)) dr. Subtract at zero to obtain its positive Maxwell spectrum Im K(−r+i0)/(πr). The same applies to G; positive plateaux and positive densities are exactly the asserted passive constitutive class. In particular this is not a mere real-frequency algebraic perturbation.

## Rational checks for a concrete band

Take a=1,b=2, ρ=(r−1)^2(2−r)^2 there and zero outside, h=ρ(r−3/2), λ=3/8, m=100, ε=1/10000. On x∈[0,3] use the symmetric interval of radius 4. The elementary bounds ||ρ||∞≤1, Lip ρ≤4 give ||rρ||∞≤2, Lip(rρ)≤9 and ||rh||∞≤1, Lip(rh)≤13/2. With π<22/7 the Cauchy estimate yields |M−100|<80, |P|<60 (farther x values are easier by distance ≥1). The cut estimate gives |Im(P/M)|≤(7/40)I. On |ξ−3/8|≤1/16 the displayed f has |f′|<32: use |ξ|≤7/16, |1−ξ|≤11/16, |1−2ξ|≤3/8 and |4ξ−1|≥1/4. Thus Im K/I≥5/8−32·60ε/20−180·32·(7/40)ε>0. The script verifies rational constants and a nonzero moment; at any positive s, P(s)<0 by reflecting r about 3/2 and using strict decrease of s/(s+r).

Reproduce numerical/rational assertions with `python3 check.py | cmp - replay.txt`. The checker is not itself a proof of the contour or contact identities. No instrument accuracy, prior densely sampled response, general moving-contact, or unique treatment of a finite-thickness substrate is claimed.
