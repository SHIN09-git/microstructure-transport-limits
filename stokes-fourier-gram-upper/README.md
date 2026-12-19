# Certified Stokes permeability upper bounds from finitely many phase Fourier coefficients

Author-self-checked research note, not peer reviewed. We give a one-sided **finite** Fourier-volume-penalty construction for the no-slip Stokes permeability matrix in a normalized periodic cell. It uses exact selected complex phase Fourier coefficients with registered coordinates, not autocorrelations, tomography cost guarantees, or a validated experimental protocol. For standard volume penalization and spectral discretization see [Angot et al.](https://doi.org/10.1007/s002110050401) and [Nguyen van yen, Kolomenskiy and Schneider](https://arxiv.org/abs/1206.0002). Earlier permeability bounds are [Rubinstein–Torquato](https://doi.org/10.1017/S0022112089002211), and an earlier scalar elliptic spectral certification method is [Vondřejc–Zeman–Marek](https://doi.org/10.1016/j.cma.2015.09.003). We do not claim volume penalization, Fourier discretization, or square-root continuum penalty behavior as original. The contribution emphasized here is a coupled penalty/cutoff with a finite rigorous upper sign, exact input requirements, noise allowance, and sharp slit rate for this scheme.

## 1. One-sided matrix formula and convergence

Use the volume-one torus of side one in dimension d≥2, viscosity one, a measurable solid S of measure s>0, and the zero-extended periodic divergence-free H¹ variational formulation
```
f·K f = sup {2 f·mean(u) − ∫|∇u|² : div u=0, u=0 a.e. on S}.
```
For regular pore boundaries this is the ordinary no-slip cell problem. If no through-flow exists in a direction the corresponding value can be zero; we do not invert K.

Let V_N be the real divergence-free Fourier space with |k|≤N including constants, and let λ=4π²(N²+1) (safe even if N²+1 is not an occupied lattice shell). For v∈V_N set Q_N(v)=∫|∇v|²+λ∫_S|v|². Define f·K_N f as sup over V_N of 2 f·mean(v)−Q_N(v). It is a finite positive quadratic form in f. Its matrix needs only phase moments χ̂_S(k−l) for retained wavevectors k,l; |k−l|≤2N. One can solve in a complex Hermitian mode convention with conjugate reality symmetry, or in a real sine–cosine basis.

For every exact supported u let v=P_Nu. Orthogonality gives ∫|∇u|²=∫|∇v|²+∫|∇(u−v)|², and the second term is at least λ||u−v||²≥λ||v||_S² because u=0 on S. Mean flux does not change. Therefore K_N ⪰ K for **every** N. This argument does not need support regularity or feasibility of v in the pore. Increasing N need not decrease each returned bound.

For convergence, |mean(v)|√s≤||v||_S+||∇v||/√λ₁ for λ₁=4π². Consequently ||v||²≤(1+2/s)Q_N(v)/λ₁. The maximizing v_N has bounded Q_N and H¹ by its variational identity and this estimate. A weak H¹/strong L² limit is solenoidal and zero on S since ||v_N||_S²≤C/λ. Its limit energy is lower semicontinuous, and its mean is the limit of the means. Taking a subsequence for the limsup proves f·K_N f→f·K f, hence matrix convergence. Neither the convergence proof nor the upper sign assumes unique connected pores.

## 2. Fixed regular geometry rate and a sharp example for the algorithm

If S has a two-sided smooth interface and the exact velocity solution u with mean cell load f has an L² Stokes traction t on that interface, then K_N−K=O(N⁻¹) in matrix norm with constants depending on that fixed shape. For any Fourier trial v, test the pore Green identity (normal outward from the pore, t=∂_n u−p n) with v. Since u is zero in the solid,
```
2 f·mean(v)−∫|∇v|²−(f·K f)
= −||∇(v−u)||² + 2∫_S f·v − 2∫_{∂S} t·v .
```
Choosing any pressure constant has no effect because the divergence-free v has zero net flux across the entire interface. This is an identity for each v, not a surface traction measurement protocol. Subtract the penalty λ||v||²_S. On the solid the gradient of v is the gradient of v−u. The elementary multiplicative trace inequality (C² boundary with fixed charts) gives ||v||_{L²(∂S)}≤C_S(a+√(a b)), with a=||v||_S and b=||∇v||_S. With B²=λa²+||∇(v−u)||², a+√(ab)≤(λ⁻¹/²+λ⁻¹/⁴)B. The two linear residual terms can therefore be absorbed into −B² at cost O(λ⁻¹/²) for fixed f. In finite dimensions the traction bound is uniform on the unit sphere of loads for this fixed geometry (use a fixed traction for each coordinate solution). No uniform constants for all microstructures or noisy images are claimed.

A half-cell straight slit 0<z<1/2 is sharp for this particular critical-penalty hierarchy. For axial forcing the exact solution is u_x=z(1/2−z)/2 in the pore, zero outside, with K_xx=1/96. For nonzero even vertical Fourier integers n its coefficient equals −1/(2(2πn)²), as follows from the distributional derivative with two equal boundary atoms. Project this exact solution into V_N. Its low-mode penalty is at most λ times the sum of squared omitted coefficients, while the omitted derivative energy has weights (2πn)². The gap K_N,xx−1/96 is at least the sum of ((2πn)²−λ)|û_n|² over omitted modes. Restricting to n=±2j, j=N+1,…,2N, gives at least 3/(512π² N) for every integer N≥1. This lower bound concerns the **algorithmic upper bias**, not sample complexity and not a minimax obstruction to different measurements. The rational replay encloses the finite slit values and does not numerically estimate the PDE solution.

## 3. A deterministic moment-error allowance

Suppose every supplied moment has complex absolute error at most ε and Hermitian consistency is imposed by averaging conjugate pairs. In an orthonormal Fourier representation with m retained wavevectors before imposing divergence, the Gram matrix error has operator norm ≤mε (row-sum bound for the scalar phase Gram, tensor identity in velocity, then orthogonal compression). Thus the approximate penalty form using Gram matrix G̃−mε I is a lower bound on the exact Q_N. Its variational reciprocal is still a permeability upper bound if the penalized operator is certified positive definite. Do not clip a possibly indefinite approximation and call the result a matrix lower bound.

A simple sufficient condition uses an independently valid solid-fraction lower bound s₀>0. The estimate above gives Q_N⪰c₀ I with c₀=λ₁/(1+2/s₀). Hence if 2λmε<c₀, the noisy upper matrix lies between the exact upper matrix K_N and (1−2λmε/c₀)⁻¹K_N. This comparison uses the same cutoff space for all loading directions. In a fixed smooth 3D geometry under these specific uniform supplied error assumptions, this crude bound balances orders N⁻¹ and εN⁵, giving O(ε^{1/6}) additive enclosure bias for an appropriate cutoff; it is not an optimal exponent or an instrument/solver complexity estimate.

## Reproduction

From this directory run `python3 check.py | cmp - replay.txt`. The checker uses the standard library and Machin alternating rational enclosures for π. For the slit, averaging in x and in the invariant transverse coordinate preserves axial mean and decreases the Fourier penalty, and symmetry leaves the real cosine basis centered on the slit. Exact finite positive pivots certify the matrix inverse brackets; the displayed decimal endpoints are rounded summaries of internal rational endpoints. The modest numerical sizes are verification examples and not recommendations for solving large materials data problems.
