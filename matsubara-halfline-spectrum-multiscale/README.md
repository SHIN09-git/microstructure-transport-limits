# A known one-sided spectral support improves unbounded Matsubara resolution to inverse square-root log

Author-side checked theory; no independent review, experiment, or priority claim. Compare the [two-sided unbounded W₁ result](../matsubara-positive-spectrum-sharp-resolution/README.md) and the [half-line onset result](../matsubara-halfline-onset-resolution/README.md). The prior here is a positive probability law supported on [A,∞), with A known but no upper support cutoff, a p-th absolute moment bound for fixed p>1, and definite prior slack. No edge-mass condition is needed. For deterministic absolute ε noise at positive Matsubara samples, sharp W₁ ambiguity is

    Θ((log(1/ε))^−1/2).

The upper uses O(log(1/ε)) selected Matsubara nodes (not all must be consecutive); the lower permits every node. Mixed-sign off-diagonal spectra and unverified support bounds are outside this theorem. Knowing only an upper bound is equivalent after reflection.

## Local analytic calibration on each energy scale

Let t=x−A, v_n=√(A−iω_n), and F(w)=w∫(w²+t)^−1 dμ(t), positive real in the right half-plane. Observations have error O(|v_n|ε) for F(v_n). Fix N a sufficiently small multiple of log(1/ε). For each scale X≥1 consider F_X(ζ)=√X F(√X ζ), the positive-real transform of t/X. We show that polynomial moments in y=(1+t/X)^−1 through degree ℓ_X proportional to √(NX) for X≤C₀N and to √N for X>C₀N are exponentially accurate at prescribed nodes, for X up to N^B with a fixed B.

* For 1≤X≤C₀N, use the first N original nodes and finite Blaschke interpolation of the bounded Cayley difference. Normalization costs exp(CN) by the square-root node spacing, as in the onset proof. At w=√X ζ for ζ in a fixed small disk about 1, the last fixed fraction of nodes j comparable to N each have |b_j(w)|≤exp(−c√(X/N)), because Re v_j is comparable to √N and the denominator is O(N) in squared norm. Therefore the residual bound is exp(−c√(NX)), plus the exponentially small sample error. Cauchy-transform bounds on this disk permit reversing Cayley and multiplying by √X with at most polynomial cost.
* For C₀N≤X≤N^B choose m=ceil(√N) nodes with approximately evenly spaced ω_n/X in a single fixed compact positive band (choose C₀ large enough for distinct separated rounded grid points). The scaled v_n/√X lie in a fixed compact of the right half-plane, separated by c|i−j|/m. Omit-one Blaschke basis interpolation then costs at most exp(Cm) by the factorial spacing bound, and each factor on the disk about 1 contracts by a fixed factor. The local error is exp(−cm) plus X ε exp(Cm), still exponentially small in √N. There are only O(log N) such blocks, so together with the initial N nodes the total is O(N+√N log N)=O(N).

Now F_X(√z)/√z=∫(t/X+z)^−1 dμ has its derivatives at z=1 equal, up to signs and factorials, to ⟨y^(j+1)⟩. Cauchy estimates on a fixed disk give the claimed errors at ℓ_X with c small enough to absorb any exp(Cℓ_X) polynomial coefficient growth; mass one supplies the zero moment.

## Upper: localize the Lipschitz tests before summation

Anchor a 1-Lipschitz t-test φ at zero. Use a fixed smooth dyadic partition of unity, first piece supported in [0,2], and later pieces χ_j supported in [X/2,2X], X=2^j. On each noninitial block, ψ_X(y)=χ_j(t)φ(t)/X is uniformly bounded and Lipschitz on y∈[0,1], supported on a fixed interval inside (0,1), e.g. [1/3,2/3]. Jackson approximation of degree about ℓ_X/2 gives error C/ℓ_X. Multiply by a bounded polynomial localization gate of the remaining degree: approximate the indicator of an interval slightly wider than [1/3,2/3] by its Bernstein-binomial polynomial. Chernoff's bound gives error exp(−cℓ_X) on the support itself and gate size exp(−cℓ_X) outside another fixed enlarged interval inside (0,1). Therefore the integrated error for this block is at most C(X/ℓ_X)μ([c₁X,c₂X])+C X exp(−cℓ_X). The polynomial integral is determined up to a comparable exponential error by the local moments. For the initial block X=1 skip the gate and use uniform approximation near y=1, giving O(N^−1/2).

On the other blocks use μ([c₁X,c₂X])≤C X^−p. Summing the first errors for X≤N gives C N^−1/2 Σ X^(1/2−p)≤C′N^−1/2. Above N the sum gives C N^−1/2 Σ X^(1−p), no larger than the same bound since p>1 and the scales are dyadic. Tail t>N^B costs O(N^−B(p−1)), made negligible by choosing B sufficiently large. All exponential approximation and low-moment errors remain negligible even after summing O(log N) blocks. Taking the dual supremum yields the W₁ upper. This proof uses scale-adapted measurements; simply cutting support and treating every absolute energy at the same resolution is weaker.

## Lower

Use the paired finite Blaschke product with zeros v_n and their conjugates from the half-line onset proof and the transform
    G_N(w)=exp(−√N w) B_N(w)/(1+w)^d,
with fixed large integer d. Its even boundary real part represents a signed measure on y=√t≥0 via (2/π)Re G_N(i y)dy and kernel w/(w²+y²). Total mass vanishes by wG_N(w)→0. A common probability baseline with sufficiently small algebraic density component in y dominates both signed perturbations, with p-moment in x finite and the prior bound respected. The sample difference is exactly zero through N and O(exp(−cN)) later since Re v_n≥c√n and the extra damping is of order √N.

On a fixed y-interval bounded away from zero and infinity, the analytic boundary amplitude is smooth and bounded away from zero. The phase derivative has magnitude comparable to √N: the added −√N y and the paired Blaschke phase have the same sign, while each fixed derivative contribution decays like Re(1/v_n) up to summable errors there. The phase second derivative stays bounded on that compact interval. A cutoff cosine test of this phase divided by C√N is uniformly Lipschitz as a function of x=A+y²; its signed pairing is ≥c/√N by integration by parts on the double-angle term. Take N proportional to log(1/ε). This yields indistinguishable positive spectra separated in W₁ by the stated order. The construction makes no claim about artificially truncated sample support or a particular analytic-continuation algorithm.

Run python3 check.py and compare stdout with replay.txt for exact rational scaling checks; this is proof-based, not a fitted experimental benchmark.
