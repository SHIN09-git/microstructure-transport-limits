# A checkerboard corner changes the very exponent of a weak contact resistance

Analytic note, author self-check. [Park and Hou, Sec. 4.1](https://users.cms.caltech.edu/~hou/papers/park_hou.pdf) discuss the classical perfect-contact checkerboard singular modes. We use such a mode as prescribed boundary data to isolate the small-interface-resistance energy response. This is a local disk transmission result, not a claim that an arbitrary periodic checkerboard or experiment excites the lowest singular mode. The host is now genuinely two-phase; the [uniform-host logarithmic detour law](../grain-junction-weak-contact-curvature/README.md) is a separate mechanism.

## Setup and three regimes

Use the unit disk with alternating quadrant conductivities k,1,k,1 where k>1, all fixed. Put a common zero-thickness interface resistance r>0 on the four radial rays. On the unit circle impose the angular boundary profile (Phi) of the first antiperiodic singular eigenmode. With r=0 the unique solution is (u_0(ho,	heta)=ho^lambdaPhi(	heta)), with
     
     λ = (4/π) arctan(k^(−1/2)) ∈ (0,1).
     
Indeed one sector of conductivity k_f rotates the state ((Phi,k_fPhi'/λ)) by the matrix with rows ((cos A,sin A/k_f)), ((−k_fsin A,cos A)), (A=πλ/2). The product for two different quadrants must have eigenvalue −1. Its trace is (2−(2+k+1/k)sin²A), giving the formula. Flux continuity in the state gives the actual angular eigenfunction from a nonzero eigenvector. Antiperiodicity over two sectors makes it periodic over the disk.

Let E(r) be the minimum Dirichlet energy (int k(	heta)|∇u|²+rac1rsumint [u]²) with the fixed outer boundary data, with E(0) interpreted as perfect continuity across the rays. Write the perfect-contact oriented normal flux on ray i as (f_i(ho)=c_iho^{lambda-1}). At least one c_i is nonzero: a nonzero mode with zero normal derivative at both ends of every quadrant is impossible for 0<λ<1. Let C=∑ c_i². Then as r↓0:
     
* If λ<1/2, (E(0)−E(r)sim A_lambda r^{2λ}), with a finite strictly positive infinite-ray variational coefficient (A_lambda) below.
* If λ=1/2, (E(0)−E(r)=C rlog(1/r)+O(r)).
* If λ>1/2, (E(0)−E(r)= [C/(2λ−1)]r−D_lambda r^{2λ}+o(r^{2λ})), with finite (D_lambda>0) below.
     
The critical conductivity ratio is (k=(1+sqrt2)^2), about 5.83. Above that ratio the first energy reduction is **larger** than any fixed multiple of r in this loading, already at fixed finite bulk contrast. No experiment or fabricated geometry is implied.

## Exact rescaling to a ray functional

Let v=u−u₀, zero on the outer circle and piecewise H¹ on each sector; define the sign of [v] as plus minus minus across the chosen normal orientation. Integration by parts gives (int k∇u₀·∇v=−sumint f_i[v]). To justify it, first work with smooth sector test functions: on a tip circle of radius η the boundary term is O(η^λ). Extend by density; near zero the linear pairing is continuous on sectorwise H¹ because (ho^{λ−1}) belongs to L^p(0,1) for some p>1, and the H^(1/2) edge trace embeds in every fixed finite L^q in one dimension. This also accounts for the prescribed data at the outer arc.

Subtract the two quadratic energies and set (ho=r s), (v(r s,	heta)=r^lambda w(s,	heta)). The exact identity is
     
     [E(0)−E(r)]/r^(2λ)
        = sup_{w outer-zero at L} [2∑∫₀ᴸ c_i s^(λ−1)[w]−A(w)−∑∫₀ᴸ [w]²],
     L=1/r,       A(w)=∫ k(θ)|∇w|² .
     
There is no asymptotic parameter left in the angular bulk law or in the unit interface penalty.

## Case λ<1/2: pure power

Call the right-hand side S(L). Extension by zero beyond its outer arc makes S(L) nondecreasing. On rays beyond s=1 the prescribed f belongs to L², giving a uniform bound by (2f[w]−[w]²≤f²). Near the tip control the weighted pairing by (A(w;B_1)^{1/2}+|[w]|_{L²(0,1)}): subtract a common mean and use sector Poincaré plus a fixed-geometry trace inequality, since the ray jumps control differences of sector means. Hölder with the preceding trace embedding then gives this bound. Allocate the near bulk and jump energy to Young's inequality there (it is disjoint from the far jump cost). Hence S(L) is bounded. Any nonzero ray coefficient can be tested by a piecewise smooth function with jump supported in 1<s<2; varying its amplitude gives a strictly positive value. Therefore (A_lambda=lim_{L→∞} S(L)) exists in (0,∞), equivalently the supremum over outer-zero compactly supported sectorwise fields. For a concrete lower bound use a tent χ(s) on [1,2] with slopes ±1 and a one-sector angular ramp from one on the chosen ray to zero on the neighboring ray. Its forcing in absolute value is at least |c_i|2^(λ−1)/4, while the quadratic cost at unit amplitude is at most k(π/4+1/(6π))+1/12. Optimizing the scalar amplitude gives the indicated positive coefficient bound.

## Case λ=1/2: logarithmic boundary between regimes

The same argument near s=1 leaves, beyond s=1, the upper bound (Clog L+O(1)). For a lower bound, on disjoint narrow angular neighborhoods of each ray, choose a one-sided angular profile with jump (c_i s^{-1/2}) for (2≤s≤L/2), tapered to zero below 1 and beyond a fixed fraction of L. Its bulk energy is O(1), since the radial and angular integrals away from the end cutoffs are bounded by C∫₁∞s⁻² ds. On the indicated jump interval the variational pairing minus its square equals (sum f_i²). The taper loses only O(1) from the logarithm and can be taken between zero and the optimal jump, giving a nonnegative net contribution. Hence S(L)=C log L+O(1).

## Case λ>1/2: a positive tip deficit after the linear term

Now complete the square:
     
     S(L)= [C/(2λ−1)] L^(2λ−1) − d(L),
     d(L)=inf_{outer-zero} [A(w)+∑∫₀ᴸ |[w]−f_i|²] .
     
Define (D_lambda) by the same infimum on the infinite sector system, permitting sectorwise H¹_loc fields modulo a common constant with finite gradient energy and square-integrable jump residual. This quantity is finite: take a fixed one-sided angular profile giving f_i on each ray beyond s=1, with a smooth cutoff near zero (where f_i is square integrable), and use λ<1 for the bulk tail. It is positive: otherwise a sequence with vanishing bulk energy on an annulus would, modulo sector means, have vanishing trace variation there, so the nearly optimal prescribed jump would have to be constant there. A nonzero (c_i s^{λ−1}) is not constant on any positive-width annulus.

For the lower bound liminf d(L)≥D_λ, take a sequence with bounded coefficients, fix a common mean on a reference annulus, and extract a diagonal weak H¹_loc limit. Local broken Poincaré controls the remaining means using jump bounds on compact radii (f is locally L² including at zero). Lower semicontinuity on increasing disks yields the global bound.

For the reverse approximation choose a finite-cost infinite field W. Let W_base be the explicit far-ray profile above, and write U=W−W_base. Its gradient and jumps have square-integrable tails. Cut U off between radii L/3 and L/2 after subtracting a common mean on that annulus. The rescaled broken Poincaré estimate bounds the cutoff error by the annular gradient energy plus (C/L) times the annular jump L² norm squared; both vanish, as do the residual tails. The subtraction changes no interior jump. Beyond the cutoff use W_base until L/2, then keep the prescribed ray jumps with angular wedges narrowed to width comparable to min(constant,(L−s)/s) as s approaches L, and turn them off over the final unit of radius. All wedges are disjoint near their rays; the bound for the extra bulk energy in this outer annulus is O((L^{2λ−2}log L)), from the derivatives in the narrowed wedge (unit-radius end cutoff included). The additional jump error is O((L^{2λ−2})). Both vanish since λ<1. The tapered construction is outer-zero on every sector. It recovers the chosen infinite cost up to o(1), so limsup d(L)≤D_λ. Substituting L=1/r proves the stated subleading deficit and its sign.

## Replay and interpretation

Run `python3 check.py | cmp - replay.txt` to check the sector transfer, critical ratio and scaled integral factors. It is not a continuum mesh solve or a verification of any manufactured checkerboard. The result is about a singular mode with prescribed activation; if a different loading cancels that mode, its corner expansion must be treated separately.
