# Positive thermal memory cannot be hidden from a gapped mean-zero volume port

Author-checked research note; not peer reviewed. This applies to body heat input and its conjugate volume temperature observation, not a surface heat-flux port.

Let κ(s)=k∞+∫(s+r)^{-1}dμ(r) be a nonnegative Stieltjes multiplier and C>0. In the homogeneous model a spatial eigenvalue λ≥0 has volumetric transfer f_λ(s)=1/(Cs+λκ(s)). If the spatial resolvent is compact and the source has positive spectral measure ρ supported in λ≥λ_min>0, the matched transfer f=∫f_λ dρ is Stieltjes **if and only if μ=0**. Thus for an insulated bounded connected specimen, a mean-zero profile in a spatial spectral gap cannot hide any nonzero positive relaxation memory, regardless of smoothness of the volume profile. A difference of two equal-integral heating/observation profiles can be implemented as a linear combination of reciprocal measurements in the linear regime. This theorem concerns exact transfer structure, not precision of such a measurement.

### Proof by a common wrong-sign point

If μ=0, then κ is constant; each f_λ has a nonnegative single-pole representation (or 1/(Cs) if the constant is zero), and mixtures preserve positivity. If μ≠0, let s=−x+iy (y>0). The imaginary part of the denominator of f_λ is

    y [ C − λ ∫ ((r−x)²+y²)^{−1} dμ(r) ].

The integral is arbitrarily large for some x in a bounded interval: fix a compact interval with nonzero μ mass, enlarge it by one at either end, and integrate in x over the enlarged interval. For 0<y≤1, each r of the inner interval contributes at least ∫_{r−y}^{r+y} ((r−x)²+y²)^{-1}dx ≥1/y. The x-average therefore diverges. Choose x,y so the displayed bracket is strictly negative for all λ≥λ_min. The same true for Im denominator on a neighborhood. At that point each f_λ has positive imaginary part, hence so does the nonzero mixture. If the transfer is Stieltjes, it is analytic on the slit plane, so this contradicts its nonpositive imaginary part.

More explicitly, the displayed spectral integral on that neighborhood is the analytic continuation of the body transfer wherever the denominator family is invertible. To justify evaluating it if a spectral interval crosses a nonreal pole along a continuation path, first observe that μ is fixed and κ has strictly negative upper-half-plane imaginary part. Put H(s)=−Cs/κ(s). On the chosen point H need not be in the component of the real-axis resolvent if ρ has unbounded continuous support, so a separate argument is required. For a **bounded connected specimen with compact spatial resolvent**, the λ support is discrete with no finite accumulation, and the denominator zeros form a locally finite set in the upper half-plane (κ is zero-free and bounded away from zero on compact subsets). Along paths avoiding these points the integral continues uniquely. On compact sets away from the poles use the large-λ uniform 1/λ bound and finite ρ mass. Thus the contradiction proves the result in this compact-resolvent case; it does not assert all abstract continuous gapped spectra. This is the setting of the bounded specimen statement.

### Two actual frequencies suffice for a single eigenmode

For λ>0 and μ≠0, put H=1/f_λ and z_j=iω_j at two distinct positive frequencies. The H difference kernel equals

    C − λ ∫ dμ(r)/[(z_i+r)(bar z_j+r)].

On the vector (1,−1) the constant term vanishes and the integral has strictly negative sign, since the two reciprocals are unequal for every rate r. The Stieltjes Gram matrix of f_λ is the congruence of this kernel by diag(f_λ(z_i)), so it fails positivity. This generalizes the [single exponential Cattaneo body witness](../cattaneo-volumetric-two-frequency-witness/README.md). A common real offset cancels in the Gram kernel.

Replay: python3 check.py | cmp - replay.txt. The checker verifies an explicit two-atom wrong-sign point and the two unequal reciprocal factors.
