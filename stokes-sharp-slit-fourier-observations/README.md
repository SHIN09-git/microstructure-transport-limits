# Sharp Fourier observation limits for axial permeability of bounded-curvature graph slits

Research note with author-side checks, not peer reviewed. For a restricted but infinite-dimensional periodic pore class, the maximum axial permeability ambiguity after observing N registered low horizontal phase Fourier modes with deterministic complex error ε is of exact order N⁻³+ε. This is not the generic three-dimensional range, not instrument accuracy, and not the cost of solving the Stokes problem. It closes the order gap between geometry and permeability only under the hypotheses below. For related classical Rellich boundary estimates see [Kenig–Koch–Pipher–Toro](https://www.math.brown.edu/jpipher/kkptjan99.pdf), and for sinusoidal roughness see the references in [the exact blind-band slit pair](../stokes-smooth-fourier-indistinguishability/README.md). The graph observation identity and the torsion Hadamard identity are not new individually.

## 1. Observation and result

In a unit periodic three-dimensional cell, use an x-invariant slit P_g with z between g(y) and H=1/2. Take g smooth and one-periodic with |g|≤1/8 and |g''|≤M for a fixed M>0. The unit-x-forcing no-slip solution is unidirectional, equal to the two-dimensional section torsion u_g, solving −Δu_g=1 with zero values on the two walls. Write K(g)=∫u_g for the axial component. The phase Fourier data at (n_x,n_y,n_z)=(0,n,0) give `H·1_(n=0)−ĝ(n)` exactly because vertical integration returns the slit thickness. Thus the observation is the 2N−1 real degrees of freedom of ĝ(n) with |n|<N, each complex coefficient known within ε. There is no need for the full cubic moment box. Section 4 extends the result to an unknown second wall using one extra vertical harmonic, and shows failure without it. The domain and conductivities outside this geometric model are not inferred.

For any two compatible graphs,
```
|K(g1)−K(g0)| ≤ C_M (N⁻³ + ε).
```
The nominal Fourier-reading ambiguity is at least c_M N⁻³ even if all vertical frequencies are also observed in the same horizontal band. For 0≤ε≤1/8 there is also a lower c ε, because shifting a flat slit wall by ε changes every phase Fourier coefficient by at most ε in modulus. Taking the two obstructions separately yields an ambiguity lower of order N⁻³+ε. This is a worst-case width over compatible geometries; if one reports a midpoint or some compatible predicted value, error guarantees differ by inessential constants. It provides no recommendation on how to fabricate or measure such ideal domains.

## 2. Uniform H¹ boundary weight, without small slopes

The proof here works for one or both graphs. Write them g,h with g∈[−1/8,1/8], h∈[3/8,5/8] (one can set h≡1/2). Periodic second derivative bounds imply a finite first derivative bound depending on M, since each derivative has zero average. Let u be section torsion and denote a=u_z at either wall, b the derivative of that wall. Vertical Poincaré and ∫|∇u|²=∫u give a uniform energy bound.

For a scalar V and vector field X the Rellich flux is X·∇V ∇V−X |∇V|²/2. Its boundary flux is
```
(X·n)(p²−q²)/2+(X·τ)pq,   p=∂_n V, q=∂_τ V.
```
The bulk divergence is ΔV X·∇V plus terms bounded by a constant times |DX||∇V|². First apply this to V=u with a smooth vertical X pointing down at the bottom and up at the top. At the walls q=0 and X·n is bounded below in terms of the slope bound, so the Rellich identity bounds ||∂_n u||_{L²(∂P)} uniformly using the energy bound and Δu=−1. Since ∂_n u at either wall is ±√(1+b²)a, this bounds the two ||a||₂ as well.

We will also use the uniform Hessian estimate
```
∫|D²u|² ≤ ∫(Δu)² + M∫_∂P (∂_n u)².
```
Indeed integrate div[(Δu)∇u−D²u∇u]=(Δu)²−|D²u|². On the boundary its flux is (∂_n u) D²u[τ,τ], and differentiating u=0 twice along arclength makes its absolute value at most |curvature|(∂_n u)²≤M(∂_n u)². All these identities can be used directly with smooth graphs; the constants only depend on the stated second derivative prior and range limits.

Now take V=u_y, which is harmonic and has uniformly bounded gradient energy by the Hessian estimate. At the lower wall its Dirichlet data are −b a. The exact normal and tangential traces are
```
p=−(a'+b)/√(1+b²),      q=−(b a'+b'a)/√(1+b²)
```
on the lower wall; on the upper wall the sign of p reverses while the q formula does not. The normal formula uses u_yy+u_zz=−1 and a'=u_yz+b u_zz. Choose the new X on the lower boundary to have components X·n=(1−b²)/(1+b²) and X·τ=2b/(1+b²); reverse the tangential sign choice on the upper boundary. These boundary vectors extend to a uniformly Lipschitz X on the slit by interpolating in the normalized vertical coordinate. This requires only b and b' bounds and the lower bound 1/4 on the aperture. Unlike the first choice of X, this one need not point outward; it is used only for the known special traces of u_y.

Substitute the traces into the boundary flux. The coefficient of (a')² is exactly one-half at each wall, because ((1−b²)²+4b²)/(1+b²)²=1. Lower-order terms are bounded in absolute value by C(|a'|(|b|+|b'a|)+(|b|+|b'a|)²). Absorb at most (a')²/4 by Young's inequality; the remaining term is uniformly integrable by bounded b,b' and the earlier L² bound on a. The bulk Rellich term is bounded by ||DX||∞ ∫|∇u_y|², already controlled. Arclength dy√(1+b²) is uniformly equivalent to dy. Thus both a are uniformly H¹ on the y-circle and hence L∞. The Hadamard weights W=(1+b²)a² on both walls are uniformly H¹. The adapted vector field is what removes the need to absorb a small-slope factor.

## 3. Transport estimate and sharpness

Interpolate g_t=(1−t)g0+t g1. The priors are convex and hold on the full interpolating path. The Eulerian derivative of u is harmonic with lower boundary value −(g1−g0)u_z and upper value zero. This follows by smooth domain differentiation, for example by a smooth pullback followed by differentiating the coercive Dirichlet form. The derivative of the torsion integral has no moving-boundary contribution from u itself because u vanishes on the moving wall. Green's identity then gives the usual Hadamard formula
```
dK(g_t)/dt = −∫_(T) (g1−g0) W_(g_t) dy .
```
The arclength factor and the normal's vertical component cancel in this formula; the factor 1+b² in W remains.

For |n|<N the Fourier coefficients of g1−g0 have magnitudes ≤2ε. The sum of the absolute Fourier coefficients of W is uniformly bounded by C||W||_{H¹}, by Cauchy–Schwarz and convergence of Σ(1+n²)⁻¹. Thus the low contribution costs at most C_M ε without a per-frequency accumulation factor of N. At |n|≥N, the L² norm of the graph difference tail is ≤2M/(2πN)², and the boundary-weight tail is bounded by C_M/(2πN). Their product costs O_M(N⁻³), uniformly in t, and integration proves the result. The extra factor of 1/N beyond geometric position uncertainty is the boundary weight's regularity and cancellation against the already observed modes.

For the exact lower, use the [two sinusoidal slit pair](../stokes-smooth-fourier-indistinguishability/README.md) with frequencies 2πN, 4πN and common amplitude c_M/(2πN)² for 0<c_M≤min(10⁻⁴,M/4). The same explicit expansion and reach bound apply, and both lie inside this bounded-curvature class. Their low data match and the permeability gap is ≥c'_M N⁻³. For the noise lower take flat g0=0,g1=ε≤1/8. Their entire complex phase observation vectors differ by at most ε coordinatewise, and the exact slit formula (H−g)³/12 gives a difference at least 9ε/256. These are two different worst-case constructions, not simultaneous additive responses in one design.

## 4. Two unknown walls: one more vertical harmonic, with a sharp obstruction if it is absent

Let the lower wall be g in [−1/8,1/8] and the upper wall be h in [3/8,5/8], both with the second derivative prior above. The thickness t=h−g ranges in [1/4,3/4]; the center m=(h+g)/2 ranges in [1/8,3/8]. The two registered horizontal Fourier bands at n_z=0 and n_z=1 give the low horizontal Fourier coefficients of
```
T(y)=t(y),       C(y)=exp(−2π i m(y)) sin(π t(y))/π .
```
They require at most 3(2N−1) real coefficient degrees of freedom. One still obtains O_M(N⁻³+ε) ambiguity for K. Full horizontal and vertical real-space images are unnecessary for this class.

The two-wall boundary weight estimates are those already proved in Section 2.

For two shapes the thickness difference Δt is observed linearly. Every c=C(y) is in the convex lower-half-plane strip Im c≤−1/(2π), so the straight segment between two such values avoids the origin and the phase cut. The center difference is exactly
```
Δm=−1/(2π) Im[ ΔC · ∫_0^1 ds / ((1−s)C_0+s C_1) ] .
```
The coefficient in brackets is uniformly W^{1,∞} in y, because the denominator modulus is bounded below and both physical graphs have bounded slopes. Along the convex interpolation in the **graphs** (not the complex data), the Hadamard derivative is Δh W_+−Δg W_−. Substituting Δh=Δm+Δt/2 and Δg=Δm−Δt/2 rewrites its integral using Δt and the real/imaginary components of ΔC against uniformly H¹ coefficients. All these observed functions have C² bounds depending only on M and fixed geometric ranges. The same Fourier tail pairing and low coefficient noise argument as in Section 3 proves the result. The exact lower from Section 3 still applies because fixing one wall is a subclass and that pair matches all vertical modes in the low band. The flat noise construction does too.

In contrast, observing only the n_z=0 coefficients can fail with **every** horizontal frequency. Compare a flat slit of thickness H and a translated-by-height slit between g(y)=a cos(2πy) and h(y)=H+g(y), with nonzero a small enough for the priors. Both projected thickness functions are exactly H. Dropping ∂_y energy in the section torsion variational principle and optimizing each vertical slice gives K≤H³/12. Equality for the actual torsion field would require zero ∂_y energy and the one-dimensional parabolic optimizer on almost every translated slice. In zero-extended periodic coordinates a field with zero ∂_y derivative is independent of y; the translated slice parabolas do not have that property. Thus the two exact K values differ, and projected thickness alone cannot always replace the extra vertical band. This does not rule out other observation protocols.

Run `python3 check.py | cmp - replay.txt` for rational checks of the conservative constants. The script is not a PDE solver or a certification that arbitrary opaque porous geometry satisfies the model.
