# Sharp angular sampling constants for planar auxetic certification

Author-checked; not independently reviewed or measured. Improves the [three-reading planar result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/92daddf805ba48256d9cfb3aaad1dc101c5fc2a8/auxetic-three-planar-readings/README.md) when additional test angles are affordable. Same SPD effective planar compliance and one-sided near−1 Poisson tests. The constants below are **asymptotic** as the per-reading tolerance δ→0; they do not substitute for guaranteed specimen homogenization or apparatus error.

Take N≥3 directions in the Kelvin angle p=(cos 2θ,sin 2θ). For N odd, equally spaced Kelvin directions minimize the worst-case all-direction amplification factor over **all** N-point designs. The sharp leading factor is

    2 sec(π/N) − 1.

For N even and tests constrained to antipodal pairs in Kelvin angle, the equally spaced design is optimal with sharp leading factor sec²(π/N). Without the pairing constraint the optimal even-N factor lies between 2 sec(π/N)−1 and sec²(π/N); we do not settle the gap. These refer to the maximum absolute |1+ν| over all directions given tested true 1+ν≤δ, not requiring lower tested bounds. The leading factor describes the upper bound with o(1) relative correction and a positive definite family asymptotically attaining it.

## Reduced angular optimization

Use the planar Kelvin blocks a,b,C and the exact expression from the parent. Normalize a=1 and set C'=(2−δ)C/(2δ), b'=(1−δ)b/δ. True measurements r_i≤δ give c'_i+b'·p_i≤1/2 exactly, with C'≥0. For the equally spaced designs, summing all tests gives tr C'≤1 and b'·p_i≤1/2, hence ||b'||≤1/[2cos(π/N)] (the circumscribed test polygon). Therefore the exact r formula gives uniformly on all directions

    r(p)/δ=2[c'(p)+b'·p]+O(δ).

Conversely any fixed candidate C'≥0,b' obeying the limiting test constraints can be shrunk slightly and mixed with a strictly interior positive definite option, e.g. C'=I/4,b'=0, before undoing the scaling. Taking the added mass of order sqrt(δ) gives a positive Schur complement for small δ even if the extremal C' is singular (the positive eigenvalue floor in the actual C is order δ^(3/2), whereas b² is order δ²). This yields the same asymptotic factor in full SPD tensors. For any set of N directions there is a gap of radius at least π/N; let p be its midpoint and c=cos(π/N). Each tested dot product t=p·p_i lies in [−1,c]. The rank-one candidate C'=p pᵀ/(2c), b'=(1/(2c)−1/2)p gives a convex quadratic c'(p_i)+b'·p_i as a function of t, equal to 1/2 at t=−1 and t=c. It is feasible and yields 2/c−1 at the midpoint. This proves the universal lower bound.

## Odd N, exact sharp factor

In any gap of the regular odd design put its two nearest directions at (c,±s), with s²=1−c². The opposite of the midpoint is also a test direction, at −e₁. For p=(u,v) inside this angular sector, c≤u≤1. Express p as positive combination λ₊,λ₋ of the two nearest points, with λ₊+λ₋=u/c. Adding the two near tests and 2c times the opposite test eliminates b' and gives
    tr(C' D)≤1/2,   D=diag(c,1−c).
The first two tests alone give
    c'(p)+b'·p ≤ u/(2c)+tr(C' Q),
    Q=(u−c)[[u,v],[v,−u−1/c]].
Now Q≤[(1−c)/c]D. Indeed the first diagonal entry of the difference is (1−u)(1+u−c), the second is positive, and its determinant is

    (1−u)/c · [u²+(2c²−4c+2)u−2c³+4c²−4c+1].

The bracket is increasing for u≥c (derivative positive there) and equals (1−c)² at u=c. This proves the upper 1/c−1/2 for the normalized c'+b'. Its negative part is bounded by ||b'||≤1/(2c), no larger. Hence the absolute leading factor is exactly 2/c−1, matching the universal midpoint witness. N=3 reproduces the factor 3.

## Even paired design

An opposite pair gives c'(p_i)+|b'·p_i|≤1/2. Write p as positive combination of the two neighboring regular directions with coefficient sum L≤1/c and L≥1. The triangle inequality and convexity of the squared C' seminorm give c'(p)≤L Σ λ_i c'(p_i), while |b'·p|≤Σ λ_i |b'·p_i|≤L Σ λ_i |b'·p_i|. Hence c'(p)+|b'·p|≤L²/2≤1/(2c²). This is sharp among paired designs: there are only N/2 unoriented projective lines, so some projective gap has radius at least π/N. At its midpoint choose C'=p pᵀ/(2c²), b'=0; all tested squared projections are at most c². The exact asymptotic factor in this paired class follows. Both optimized design factors approach one with leading excess π²/N²; for even unrestricted N the lower/upper bracket has the same leading excess as N grows.

Run python3 check.py and compare replay.txt for the exact polynomial determinant/sign checks and representative design factors. No microgeometry is inferred merely from compliance readouts.
