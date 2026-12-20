# Sharp exponential reversal at finite small thermoelectric coupling

Research note, author checked, not peer reviewed. This strengthens the [weak-coupling theorem](../weak-contrast-seebeck-sharp-exponential/README.md): the sign and its exponential size hold for a fixed nonzero coupling amplitude in a small supplied interval, even as the thermal contrast tends to one. All coefficients are nondimensional and transport is linear in the driving forces; no device efficiency, laboratory tolerance, or feasible hierarchical manufacture is implied.

Use the same local law L(k,S) with electrical conductivity one. Fix a small amplitude 0<τ≤τ_0 and allow 0≤S(x)=τ s(x)≤τ and 1≤k(x)≤1+h. In the zero-average-electric-current experiment with mean thermal force e_x, let A_h(τ) be the supremum, over these periodic phase laws, of max{−e_x^T S_eff e_x,0}. Then for positive constants and all sufficiently small h>0,
```
c τ exp(−C/h) ≤ A_h(τ) ≤ C τ exp(−c/h),   uniformly for 0<τ≤τ_0.
```
The lower family has three isotropic phases and can take all local slopes strictly positive. The iterated laminate has exact spatial axis decoupling; finite periodic approximants preserve the strict sign, not an asserted exact symmetry. At h=0 sign reversal is impossible for every τ≤1 by the simple estimate below.

## 1. Eliminate the electric field exactly at open circuit

Let P be the L² orthogonal projection onto mean-zero periodic gradients, and P_0 the projection onto affine-periodic gradient fields (mean-zero gradients plus constant vectors), Q=I−P_0. Prescribe the mean thermal force e_x and vary both periodic and affine electrical forces. Stationarity in the electric field enforces both divergence-free current and its zero mean. If g_τ=e_x+∇u_τ is the thermal field in this experiment, minimization gives electrical force −τ P_0(sg_τ). In particular
```
e_x^T S_eff e_x = τ ∫s(g_τ)_x,
g_τ = argmin_(g=e_x+∇u) [ ∫k|g|² + τ²∥Q(sg)∥²_2 ].
```
This is an exact projection, not a first-order expansion. If g_0 is the unperturbed scalar thermal field, subtract the two stationarity equations and test with g_τ−g_0. With k≥1 and orthogonal Q the result is
```
∥g_τ−g_0∥_2 ≤ τ²∥s g_0∥_2.
```
At h=0, g_0=e_x; therefore ∫s(g_τ)_x≥∫s−τ²∫s²≥(1−τ²)∫s, proving the stated same-sign result.

## 2. Uniform upper bound for appreciably finite τ

The thermal-only estimate in the weak-coupling note yields a p≥c/h with ∥g_0−e_x∥_p≤1/4. On the bad region B={|g_0−e_x|>1/2}, this implies
```
|B| + ∫_B |g_0|² ≤ C 2^(−p) =: E_h
```
by Markov and ∫_B |g_0−e_x|²≤2^(p−2)∫|g_0−e_x|^p. In the complement (g_0)_x≥1/2 and |g_0|≤3/2. Denote a_s=∫s. Then
```
∫s(g_0)_x≥a_s/2−C E_h,    ∥s g_0∥²_2≤(9/4)a_s+E_h.
```
The lower bound uses the two terms on B bounded by |B| and Cauchy–Schwarz; s²≤s bounds the good-region energy. Therefore
```
|∫s(g_τ−g_0)_x|≤τ²√a_s √((9/4)a_s+E_h)≤Cτ²(a_s+E_h).
```
Choose a fixed τ_0 sufficiently small, so for all τ≤τ_0 one obtains ∫s(g_τ)_x≥a_s/4−C E_h. This gives the exponential upper bound and also a stronger restriction: for a reversal the mean of the normalized local coefficients must itself be exponentially small. A bound on the small-contrast derivative alone would not have given this conclusion at fixed τ.

## 3. Uniform lower bound by a sparse support

In the nested-rotation geometry of the weak-coupling note let T be the innermost target (and its reflection copies after the last laminate). The scalar thermal field at mean e_x is constant in the target of each precursor; mirrored copies have the same x component. The constants in the previous proof can be chosen uniformly so that at small h that component is ≤−0.4 and |g_0|≤2 there. To check these numerical margins, in the ideal alternating transfers the norm factors per pair are (R+R^(−1))/2, at most exp(h²/2); an unpaired factor is at most R and at least 1/R. As N≤14/h, for h≤0.1 the ideal norm is bounded from above by R exp(7h/2)<1.6 and from below by 1/R≥10/11. The direction after N maps has cosine ≤−1/2. Choose the same fixed small fraction w so the earlier telescoping transfer error is <0.05, which leaves the stated margins. Rational approximation of finitely many normals may use any small remaining margin. The target volume m_T=w^N gives m_T≥exp(−C/h).

One may choose finite periodic approximants with ∫_T (g_0)_x≤−0.35 m_T and ∥g_0 1_T∥_2≤3 sqrt(m_T), where m_T now denotes their target measure (comparable to the limiting fraction). To verify the local energy assertion without assuming unproved strong convergence, perturb only target k by an independent small scalar b. The derivative of the scalar homogenized x energy at b=0 is ∫_T|g_0|² by stationarity and the same uniform L² minimizer comparison used earlier. The derivative of the mixed term under a target-only infinitesimal Seebeck perturbation is ∫_T(g_0)_x. Both derivatives converge to the hierarchical values: use uniform O(b²) remainders (including for a signed b in a small fixed neighborhood), apply successive homogenization at fixed b, and then take b→0. The target volumes also converge by the repeated laminate averages. Thus the asserted two inequalities hold once scales are sufficiently separated at each h; no effective period-count bound is imposed.

For s=1_T, the exact force estimate now gives ∫_T(g_τ)_x≤(−0.35+3τ²)m_T≤−0.3 m_T for τ≤0.1. Uniformity in τ comes from a target-localized error of order τ² m_T, not a geometry-independent error of order τ². To make all coefficients strictly positive while retaining S≤τ, first use (τ/2)1_T, then add the common scalar τ m_T/20 to every local coefficient; by the gauge identity this adds exactly τ m_T/20 to the measured longitudinal coefficient. The effective coefficient is then at most −0.1 τ m_T, with three distinct phases (the target differs in S from its equal-k host and the other host has the other k). This proves the finite-coupling lower bound.

## Replay and scope

Run `python3 check.py | cmp - replay.txt`. The checker confirms the localized inequality in several concrete finite-dimensional SPD projection examples in normalized units and the arithmetic in the uniform target margin; it is not an additional homogenization theorem. For constitutive context compare [Grabovsky, exact relations for 2D thermoelectric composites](https://arxiv.org/abs/2010.05051), Section 2. No new conclusion about arbitrary σ(x), large τ, nonlinear temperature variation or boundary devices is made.
