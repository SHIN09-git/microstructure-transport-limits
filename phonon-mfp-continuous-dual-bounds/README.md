# Exact continuum uncertainty brackets for six synthetic phonon-grating readings

Research draft, author self-checked; no independent review, measured dataset, or claim about instrument tolerance. This is a reproducible small calculation for the normalized **projected** spectrum kernel of [Minnich, Phys. Rev. B 91, 085206](https://doi.org/10.1103/PhysRevB.91.085206), Eq. (14), not the angularly averaged isotropic radial kernel. The model probability μ is the *conductivity-weighted* distribution of absolute projected paths x∈[0,1], assuming bulk normalization is known. It may have atoms. Readouts are F(p)=∫(1+px²)^(-1)dμ, where p is nondimensional squared wavenumber.

Synthetic centers use masses 0.20,0.30,0.35,0.15 at x=0.14,0.35,0.64,0.86 and p=1/4,1,4,16,64,256. Each admitted curve can differ from these exact centers by 0.001 independently in absolute value. Here the **same six readings** tightly constrain the mean, but hardly determine the fraction carried at paths at most 0.5:

| Quantity | Strictly checked outer interval (rounded outward) | Feasible span (endpoints rounded inward) |
|---|---:|---:|
| Average projected path | [0.48284, 0.48927] | [0.48288, 0.48923] |
| Accumulation at x≤0.5 | [0.24266, 0.85189] | [0.24354, 0.85178] |

The feasible span gives every interior value by convex mixing of two admissible positive laws. In particular the CDF ambiguity is not caused merely by poor numerical conditioning of one optimizer. The two near-extremal CDF laws place about 61% of their mass at 0.500 and 0.501 respectively, on opposite sides of the threshold; such concentration may be inappropriate if independently excluded by a known density bound. The included [density-prior rate](../phonon-mfp-accumulation-rates/README.md) concerns a related kernel and a different class; do not identify that analytical model with this synthetic projected calculation.

## Why the enclosure is valid between grid nodes

For any real coefficients c_j and intercept z, a pointwise upper bound for test f(x) by z+∑c_j K_j(x) implies
    
    ∫f dμ ≤ z+∑ c_j b_j + ε∑ |c_j|,

where b_j are the six reported centers. Lower bounds apply this to −f. Candidate coefficients were obtained by a floating-point mesh linear program, then rounded to exact rationals. **The proof does not rely on that solver or on eventual support lying on its mesh.** The verifier partitions the continuous unit interval into 2048 dyadic cells and computes an exact intercept enlargement. On each side of any test jump, the test is affine or constant, and the derivative of the proposed majorant is available exactly at each midpoint. For half-width h, a deficit from the midpoint plus h times the slope discrepancy plus h²/2 times a uniform second derivative bound covers the entire closed cell. For each kernel |K''_p| ≤ 2p+8p max_(u≥0) u/(1+u)^3 <4p, with the maximum 4/27 at u=1/2. The rational checker treats both sides of the possible boundary jump at x=0.5, enforcing both one-sided inequalities there, so the actual closed-event atom convention is covered. It then verifies the explicit atomic primal witnesses by exact rational summation, including positivity, mass, and all six measurement windows. The mesh is an interval cover for exact inequalities, not a discretization assumption on μ.

Run python3 check.py | cmp - replay.txt with Python standard library only. Exchanging synthetic centers for a material's projected readings would require independent kernel validation, bulk calibration, and a defensible noise envelope before these intervals could be interpreted physically.