# Gaussian thermal readout: every memory atom is visible in the relaxation sign, but weak diffuse memory may not be

Author-checked research note; not peer reviewed. All results concern a homogeneous halfspace, an identical pump/probe Gaussian envelope (radial mode weight proportional to exp(−bq)), and ideal analytic impedance. They do not specify a practical finite noisy apparatus.

Let κ(s)=k∞+∫(s+r)^{-1}dμ(r) be a nonzero Stieltjes conductivity with nonnegative memory measure, and C,b>0. Up to a positive constant the Gaussian readout is

    Z_b(s) = κ(s)^{-1} E( sqrt(bC) sqrt(s)/sqrt(κ(s)) ),
    E(w)=exp(w²) erfc(w).

This follows by integrating [κ(Cs+qκ)]^{−1/2} against exp(−bq) dq, changing the variable to the square root and continuing from positive s. The principal individual roots of s and κ define an analytic formula in the slit plane because κ has no zeros there. Two conclusions are possible:

1. If μ has any nonzero atom (even if embedded in a continuum), Z_b is **not** Stieltjes, at every finite b>0.
2. Some nonconstant κ with continuous-density diffuse memory **do** give a positive relaxation spectrum for the Gaussian readout, even though sufficiently high pure lateral modes fail. For example take b=C=k∞=1 and μ with density ε(r−1)(2−r) on [1,2], where 0<ε≤1/10000.

### Atomic obstruction

At a rate r carrying mass m>0, as s=−r+iy with y↓0, y κ(s)→−i m. This is dominated convergence on every finite interval, since |y/(r′−r+iy)|≤1; the distant tail is controlled by the weighted integrability of μ. This also applies at r=0. The argument w tends to zero, E(w)→1, and Z_b(−r+iy)/y→i/m. Its imaginary part is strictly positive at some upper-half-plane points. A Stieltjes function is nonpositive in imaginary part throughout the upper half-plane. In particular this generalizes the [single-atom Cattaneo Gaussian case](../cattaneo-gaussian-spot-structural-separation/README.md), but does not provide its quantitative real-frequency separation.

### Diffuse positive example

Write κ(s)=1+ε J(s) for the specified polynomial density. For x∈[1,2], the upper trace of J(−x) is the sum of a difference-quotient integral, (x−1)(2−x) log((2−x)/(x−1)), and −iπ(x−1)(2−x). The first term has magnitude ≤1 because the density has derivative bounded by 1. The second is bounded by 2/e and the third by π/4, so |J|≤3 including the limiting endpoint values. For x outside [1,2], J is real and |J|≤1/2 by comparison with the limiting endpoint integrals. Thus κ>0 on the negative real upper lip outside the memory band, where w is purely positive imaginary and Im E(w)≤0.

Within the band set δ=3ε, w₀=i√x. From |κ−1|≤δ≤1/4 one has |w−w₀|≤2δ by integrating the derivative of κ^{-1/2} on the segment from 1 to κ. Both arguments and that segment in the w-plane have real part ≥−1. The integral E(w)=2/√π ∫₀∞ exp(−t²−2wt)dt gives |E|<6 and |E′|<24 there, by shifting t by 1 and bounding the resulting Gaussian zeroth and absolute first moments. Hence |E(w)/κ−E(w₀)|≤72δ. The baseline magnitude of the negative imaginary part e^{−x}erfi(√x) exceeds 1/9 on this band; the perturbation is at most 216/10000<1/9. Therefore the upper-lip imaginary part stays negative on the whole band. The slit-plane formula is bounded at zero and continuous on each lip at rates 1,2. At large |s|, κ=1+O(1/|s|) and w=√s+O(|s|^{−1/2}), with Re w≥−1. Integration by parts in the integral for E gives E(w)=O(|w|^{−1}) uniformly under that condition. Cauchy's formula then represents Z_b by its nonnegative cut density −Im Z_b/π; both the outer contour and endpoint indentations vanish. This proves Stieltjes positivity for this diffuse example. Its pure-mode high-q sign still fails by the [general cutoff](../continuous-thermal-memory-cutoff/README.md).

An atom detection statement here is a statement about exact analytic structure. A continuous spectrum can approximate an atom on a finite measured band; the results do not make that statistical distinction automatic.

Replay: python3 check.py | cmp - replay.txt (checks rational margins and exact low-edge integrals).
