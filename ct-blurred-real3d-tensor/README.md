# Blurred equal-view fixed-contrast materials with all three eigenvalues different

Research stage, author-side self-check. This extends the [one-coordinate corrugation theorem](../ct-blurred-layer-sharp-stability/README.md) to genuinely two-coordinate interfaces and supplies a direct three-dimensional **normal-load** expansion. No planar reciprocity is used. This is an ideal imaging and continuum conduction result, not evidence about a particular scanner, rock, or fabrication process.

Let a>b>0 be fixed conductivities, A=(a+b)/2, H=2ab/(a+b), and Δ=a−b. In the normalized periodic cell T³ put phase a on 0<z<1/2+g(x,y) and b elsewhere. Compare

```
g_m(x,y) = (κ/m²) [cos(2πmx)+cos(2πmy)],
h_m(x,y) = (κ/m²) [cos(4πmx)+cos(4πmy)],  κ=0.01.
```

Both phases have half volume, are smooth layers with the same tangential winding and no normal winding, and the boundary reaches at least 1/8 by the earlier tangent-ball argument: the operator norm of the horizontal Hessian is at most 16π²κ<2, even for h_m, and the flat and corrugated interfaces stay at least 0.48 apart. The x,y dependence is genuinely two-dimensional. Both height distributions are identical because integer dilation preserves Haar measure on the horizontal torus. Their phase-image Fourier coefficients agree at every mode with total frequency |k|<m: nonzero differences have horizontal component of magnitude at least m, and horizontal-zero coefficients agree by height distribution. Under a fixed Gaussian PSF the L² image distance is O(m⁻¹exp(−2π²σ²m²)); at ±m e_x,±m e_y and k_z=0 the coefficient difference is exactly κ/(2m²), so the Gaussian images are distinct at infinite precision.

Yet their directional spectra differ. Put c=πΔ²κ²/(a+b)>0 and r=H²/(ab)<1. The theorem is

```
K(g_m)−K(h_m) = c m⁻³ diag(1,1,−2r) + O(m⁻⁴).
```

The tensor of each is exactly diagonal and its two tangent axes have the same response, by x and y reflection and permutation symmetry. In particular all three eigenvalues differ (largest double tangential, smallest normal for large m), and the trace differs by 2(1−r)c m⁻³ to leading order. The directional gap is **not** sign-definite in three dimensions; tangential and normal responses move oppositely. A hard imaging cutoff Q leaves a true trace and tensor ambiguity of order Q⁻³ using m=⌊Q⌋+1. For adversarial L² image noise δ under the Gaussian PSF, midpoint indistinguishability again gives a worst direction, eigenvalue or trace estimation lower bound of order (log(1/δ))⁻³/². No universal upper tensor rate is claimed for arbitrary pairs.

## Tangential quadratic form

For g=ε p(j x,j y), p any fixed finite zero-mean trigonometric polynomial, and |ε|j sufficiently small, the symmetry-independent tangential block has
```
A I₂ − K_tan = Q_g + O_p(j² |ε|³),
Q_g = (Δ²/(a+b)) sum_{k≠0} |ĝ(k)|²
      [q qᵀ /( |q| tanh(|q|/2))],   q=2πk.
```
The corrector forcing under tangential load e is Δ integral (e·∇g) v(x,y,1/2+g). Replacing the interface trace by its flat value separates into horizontal Fourier modes. Each mode has harmonic vertical solution with the two half-layer impedances from the preceding theorem; its minimized Dirichlet energy at the forced trace is (a+b)|q| tanh(|q|/2) times the squared Fourier trace. Evaluating the response to i Δ(e·q) ĝ(k) gives the above matrix. The flat-response corrector gradient has supremum O_p(j |ε|) by finitely many explicit hyperbolic modes. The displaced strip has volume O_p(|ε|); the strip-energy perturbation and the trace displacement at the flat response are O_p(j² |ε|³), and the gradient-dual residual is O_p(j |ε|^{3/2}) by vertical integration and Cauchy–Schwarz. This is the same variational remainder argument as for one mode and is uniform on unit tangent loads. Fourier normalization is complex with contributions from both signs: a real unit cosine has two coefficients of modulus 1/2.

## Direct normal-load expansion in three dimensions

The fixed reference coefficient a₀(z) jumps at 1/2 and at the periodic seam. Let Φ(x,y,z)=(x,y,z+w), w=g(x,y) χ_j(z), with χ_j=1 at z=1/2, zero outside |z−1/2|≤c₀/j and derivative bounded by Cj. It is an orientation-preserving bijection for j |ε| small. The composition of an affine-periodic potential with Φ is again the same affine load plus a periodic function, and vice versa. Pullback therefore gives the exact reference tensor a₀G. Write c=∇_tan w and d=1+∂_z w. Direct differentiation gives
```
G = det DΦ · (DΦ)⁻¹ (DΦ)⁻ᵀ
  = [ d I₂   −c       ]
    [ −cᵀ    (1+|c|²)/d ].
```

The reference normal total gradient is E₀=(H/a₀)e_z. Its linear energy variation is zero because ∂_z w has zero horizontal mean. The first-order forcing vector is −H∇w (the reference flux H is constant); the direct second-order energy is H² integral a₀⁻¹|∇w|². Consequently the second-order **effective** increment is not just that direct term; subtract the optimizing first-order field relaxation. Completing a square gives exactly the quadratic coefficient
```
H² inf_{v periodic} integral a₀ |∇v−a₀⁻¹ ∇w|².
```

For completeness, expanding G uniformly on its support gives linear and quadratic sizes O(j|ε|), O(j²ε²) and a cubic remainder O(j³|ε|³). The support volume is O(1/j). If u is the correction relative to E₀ and u₁ its solution for the linear forcing in a₀, ellipticity and the two variational equations give ||∇u||₂+||∇u₁||₂≤C √j |ε| and ||∇(u−u₁)||₂≤C j^{3/2}ε². The minimized energy equals the baseline plus the coefficient perturbation at E₀ minus the exact corrected-field energy. Expanding these terms with the just-stated norm estimates leaves O(j²|ε|³), uniformly as j grows. This controls the scale of the discarded cubic contribution rather than assuming a perturbation series uniform in wavelength.

Inside each phase put u_phase=v−w/(its conductivity). The residual energy is its ordinary Dirichlet energy; continuity of v requires u_a−u_b=(1/b−1/a)g at z=1/2 and no jump at z=0 because w=0 there. Conversely any pair of phase potentials with exactly those jumps reconstitutes a periodic continuous v. Thus the optimized coefficient depends only on the graph displacement, not the chosen cutoff. At a horizontal Fourier mode q, let the two corrugated-plane traces be X,Y, the seam trace S, and X−Y=d_q=(1/b−1/a) ĝ(k). With c_q=coth(|q|/2), s_q=csch(|q|/2), the harmonic energy is
```
|q| [ c_q (a|X|²+b|Y|²+(a+b)|S|²)
      −2s_q Re((aX+bY) conjugate(S)) ].
```
Set P=(aX+bY)/(a+b). Then a|X|²+b|Y|²=(a+b)|P|²+ab/(a+b)|d_q|², and the positive quadratic part in P,S minimizes at zero. Thus the optimized normal increment is
```
K_zz−H = (H²/(ab)) tr Q_g + O_p(j² |ε|³),
```
using c_q=1/tanh(|q|/2). This calculation is directly three-dimensional; horizontal Fourier modes have two coordinates. It explains why normal and tangential responses shift oppositely without identifying any 3D reciprocal law.

For p=cos(2πx)+cos(2πy), Q_g is scalar and equal on both tangential axes; Q_{h_m} is twice Q_{g_m} to leading order at the same amplitude. Inserting ε=κ/m² gives the theorem and the trace difference above. For fixed a≠b the trace coefficient is positive, although the determinant cancels at order m⁻³ because AH=ab. No exact determinant equality is claimed.

## Numerical check and scope

The accompanying Q1 computation is performed on one repeating horizontal tile, which is justified by translation invariance and uniqueness of the periodic corrector modulo constants. A smooth-in-first-derivative vertical map flattens the geometry, and numerical Gauss quadrature integrates the pulled-back coefficient. The checker computes small corrections without subtracting two nearly equal bulk energies. The displayed tangential differences are within about 0.6% of the leading formulas and normal differences within about 5% on the chosen fixed scaled mesh. The discrete values are not certified intervals and the proof above is analytic; finite-mesh agreement is a sign/factor check.

Classical rough-interface and thin-layer perturbation results include [Nevard–Keller](https://doi.org/10.1137/S0036139995291088) and [Alali–Milton](https://doi.org/10.1016/j.jmps.2013.08.022). The narrower synthesis here pairs identical coarse spatial phase images with an all-three-eigenvalue difference at fixed material contrast, positive reach, and a matched-scale direct 3D expansion; no priority or publication tier is asserted.

Run `sha256sum -c SHA256SUMS` and `OPENBLAS_NUM_THREADS=1 python3 check.py | cmp - replay.txt` with NumPy/SciPy.
