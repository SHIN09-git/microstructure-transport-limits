# Three-dimensional isotropy uniformly limits phase-power switches

Author-checked continuum result; not independently reviewed or measured. Same local phase-power criterion h=2xk'/k−1 in the [Arrhenius series](https://github.com/SHIN09-git/microstructure-transport-limits/blob/01844b2291d3281348e1205ff3813fc0b074b884/arrhenius-power-dominance-switches/README.md), now for dimension d≥3 with scalar effective tensor (isotropy to second order at equal contrast suffices). This has a different conclusion from the [exactly isotropic planar construction](https://github.com/SHIN09-git/microstructure-transport-limits/blob/72ded40748d72960061349d9be472d24ae4ef26e/arrhenius-planar-isotropic-switches/README.md). The weak-contrast isotropic moment is classical; see [Golden et al. 2023](https://doi.org/10.5194/npg-30-527-2023) and [Golden–Papanicolaou 1983](https://www2.math.utah.edu/~golden/docs/publications/Golden_Papanicolaou_CMP_1983.pdf). The application here is a uniform switch-count bound, not a new derivation of the isotropic sum rule itself.

## Uniform bound on all fractions, even half

Write z=(sqrt(x)−1)/(sqrt(x)+1). For any compact positive contrast band, let r be its largest absolute z coordinate, and choose r<R<1, 0<s<1. Set

    q=r/R, b=(q+s)/(1+qs), B_R=1+2(1+R²)/(1−R²),
    A_f=max{ |2f−1|, 8sR f(1−f)(1−2/d) }.

The number of zeros of h in the band, counted with multiplicity, is at most

    log(B_R/A_f) / log(1/b).

In d≥3 the bound is uniform in f∈[0,1], since A_f has a strictly positive minimum. For example in d=3, choosing the band [1/49,49] (r=3/4), R=7/8 and s=1/2 gives a bound of at most 81 zeros for **every** fraction, using A_f≥1/4. The number 81 is conservative, not sharp. In contrast unbounded switch counts were proved at half fraction for actual planar isotropic examples and for anisotropic examples. This does not claim that genuinely isotropic three-dimensional composites have exactly one crossover.

## The two isotropic anchors at equal contrast

Let P_∇ denote the gradient projector on zero-mean periodic gradients and χ the phase-2 indicator. Differentiating the cell equation at x=1 gives E'_1=−P_∇(χe). Thus k'(1)=f and its second derivative is −2||P_∇(χe)||². The trace of the quadratic form e↦||P_∇(χe)||² is f(1−f): for each nonzero Fourier vector ξ the projector has rank one, and Parseval sums the squared nonconstant Fourier coefficients of χ. Under second-order isotropy this form is f(1−f)/d times the identity. Consequently

    h(0)=2f−1,
    h_z'(0)=8 f(1−f)(1−2/d).

The notation h(0) in these two formulas refers to the z coordinate (equal contrast x=1). The second identity differentiates 2xk'/k and uses dx/dz=4 at equal contrast. In the half-volume case h is forced to have a simple zero with positive slope for d≥3. In d=2 the same slope is zero instead; the argument does not supply a uniform root count there.

## Zero-count proof

The half-plane Schwarz–Pick argument in the previous note gives |h(z)|≤B_R on |z|≤R. Define H(u)=h(Ru)/B_R on the unit disk. If m zeros (including multiplicities) lie within |u|≤q, divide H by their finite Blaschke factors. The quotient stays bounded by one by removability and the boundary modulus, so for |u|≤s each factor has magnitude at most (q+s)/(1+qs)=b. Therefore on this circle |H|≤b^m. Cauchy gives both |H(0)|≤b^m and s|H'(0)|≤b^m. Inserting the two anchors proves the count. This proof counts an arbitrary finite subset, so also rules out an infinite sequence with the stated uniform data. To see positivity uniformly, write u=|2f−1| and c=2sR(1−2/d)>0; then A_f=max(u,c(1−u²)), whose minimum is the positive intersection of its two terms. The integer example uses B_R=241/15 and b=19/20 and verifies the displayed integer bound by exact powers.

## A small universal near-equality neighborhood

For d≥3 and f∈[1/4,3/4], h_z'(0)≥1/2. On |z|≤1/4, Cauchy's bound using R=1/2 gives |h_z''|≤32·13/3. In particular on |z|≤1/1024 the real derivative is at least 1/4. If |2f−1|≤(1/1024)/8, there is exactly one zero in this window, by endpoint signs and strict increase. As f→1/2 its location obeys, uniformly over these isotropic geometries,

    log x_* = −2(2f−1)/(1−2/d) + O((2f−1)²).

The uniform remainder follows from the same second derivative bound and log x=4 artanh(z). This predicts the local sign and leading displacement at equality, not the location of any other crossings or an instrument precision.

Run python3 check.py and compare replay.txt for exact constants, the dimension switch and the stated 81-zero conservative numerical illustration.
