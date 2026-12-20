# Sharp one- versus two-weight boundary stability for an interior flexoelectric contrast

Research draft, author self-checked; no independent review, experiment, or electrode fabrication claim. Use the constant-permittivity bounded sample model in the [two-weight note](../flexoelectric-boundary-two-weights/README.md), with contrast g supported in a known compact interior region K and arbitrary smooth compactly supported displacement actuations. Each **weight** is a predetermined harmonic test h defining the full actuator functional F_h(u)=∫g T(u)·∇h from weighted electrical conormal flux, with T=Δ−∇div. The measured norm is the H₀²(Ω) dual norm; it is not the error on a finite set of scalar readings. The [finite-loading obstruction](../flexoelectric-finite-smooth-boundary-no-go/README.md) remains in force.

## Results

* A single harmonic weight h=x₁ gives uniqueness and optimal H^-1 stability for a compactly supported contrast: ||g||_(H^-1(R³))≤C||F_h||_(H₀²(Ω)^*). This does not contradict the one-weight gauge for unrestricted support: that gauge need not vanish near the boundary.
* No single smooth harmonic weight gives any better H^-s estimate for s<1, uniformly over a full interior-supported contrast class. Thus two distinct weights are needed for L² stability.
* Two weights give L² stability, and they can both be confined to the same arbitrary open boundary patch, provided K lies inside a larger smooth relatively compact U whose exterior in the sample is connected. There is no bound on the magnitude, complexity or physical realization of the patch weights asserted here. In particular the statement does not impose a fixed finite electrode grid.

## One linear weight: upper

Let R=T(g e₁), the compactly supported distribution explaining the functional. Its H^-2(R³) norm is controlled by ||F_h||, by multiplying any global H² test by a fixed cutoff equal to one near K. In Fourier variables,
     
     |Rhat(ξ)| = |ξ| |ξ_perp| |ghat(ξ)|.

Consequently ||∂₂g||_(H^-1)≤C(||R||_(H^-2)+||g||_(H^-2)), splitting at |ξ|=1. For compact support in a fixed x₂ interval, there is a negative-order directional Poincaré inequality ||g||_(H^-1)≤C||∂₂g||_(H^-1). To see it, Fourier transform in the other two coordinates, let t²=1+|ξ_other|², and let F(λ) be the one-dimensional transform of a function supported in that interval. The weighted transform norm is A=∫|F(λ)|²/(t²+λ²)dλ. Testing against χ(x₂)exp(iλx₂), with fixed cutoff χ=1 on the support, gives |F(λ)|²≤C (t²+λ²) A by duality with the corresponding H_t^1 norm, uniformly for t≥1. Thus a sufficiently small common band |λ|≤η contributes at most A/2. The remaining band is bounded by η^(-2)∫λ²|F|²/(t²+λ²), as required. Now absorb the lower H^-2 term by compactness on bounded support: a unit H^-1 sequence with R→0 would have an H^-2 limit still with R=0. For compact distributions R=0 implies g=0, via continuity/analyticity of the Fourier transform and the displayed symbol (its exceptional set has empty interior). This contradicts the estimate with the lower term retained. The proof uses no boundary conditions on g other than known compact interior support.

## Every single weight loses at least a derivative

For a nonconstant harmonic h choose a nonzero smooth spatial cutoff χ supported inside an allowed interior ball on which ∇h≠0. For a normalized oscillatory sequence g_n=χ exp(i n h),
     
     g_n ∇h = (in)^(-1) ∇(χ exp(i n h))−(in)^(-1) exp(i n h)∇χ.

The gradient term is killed exactly by T, so ||F_h||=O(n^-1); the test is compactly supported in the sample. Meanwhile ||g_n||_(H^-s) is bounded below by c n^-s for 0≤s<1: the local phase is nonstationary, Fourier mass below a sufficiently small fraction of n decays rapidly, and the total H¹ norm is O(n), so a fixed fraction of L² mass lies below a sufficiently large constant times n. Real perturbations can be used by selecting cosine or sine; constants can be absorbed. A constant h supplies no data at all. This proves the lower bound and under H^r priors gives the sharp L² interpolation exponent r/(r+1) for the one-linear-weight design.

## Two weights on a partial boundary patch

With full boundary weights use h_i=x_i for i=1,2. Fourier symbols jointly control ||g||_L² up to the lower ||g||_H^-1 term since ||Proj_(ξ-perp)e₁||²+||Proj_(ξ-perp)e₂||²≥1. The lower term is removed by the same compactness argument, or by the pointwise jointly nonvanishing symbol off ξ=0. Thus this pair is stably injective on K even without the quadratic weight needed in the unrestricted-support theorem.

For an accessible boundary patch Γ, use classical partial-boundary Runge approximation (compare [Rüland and Salo](https://arxiv.org/abs/1708.06307)): functions harmonic throughout Ω with smooth trace compactly supported in Γ can approximate the two linear functions in L²(U) and consequently in C¹(K) by interior harmonic estimates. The qualitative duality is direct: extend an L²(U) functional by zero, solve the grounded Poisson problem, and if it annihilates all patch solutions its solution has Dirichlet and Neumann zero on Γ. Unique continuation in Ω minus the closure of U forces the solution zero there. Testing against each globally harmonic linear function then gives zero by Green's identity, so the two linears are in the L² closure. For the resulting h_i, operator perturbations T[g(∇h_i−e_i)] have H^-2 norm at most C||∇h_i−e_i||_(C(K))||g||_L². Approximate closely enough to absorb both terms into the exact two-linear estimate. This proves stable recovery from the two patch-supported weight functions, with an unrestricted actuator family and no assumption of small boundary weight norms.

Run python3 check.py | cmp - replay.txt for the exact one- and two-weight high-frequency symbol identities.