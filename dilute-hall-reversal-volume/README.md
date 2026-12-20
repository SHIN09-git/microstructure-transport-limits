# Sharp dilute-volume tradeoff for weak-contrast Hall reversal

Research note, author checked, not peer reviewed. Companion to the [three-phase exponential Hall reversal](../three-phase-hall-exponential/README.md). Total inhomogeneous Ohmic volume, not just the contrast, limits the size of a macroscopic reversed Hall response in this model. No transducer geometry or real field-dependent symmetric conductivity is assumed.

Use A_B=σI+[aB]_× as in the companion, 1≤σ≤1+h, 0≤a≤1, B=t b, |b|=1. Suppose the volume where σ differs from its background value 1 is at most V∈(0,1]. Denote by H_t(b) the projected axial skew conductivity divided by t. Uniformly at small h and 0<t≤t_0, the optimum negative excursion obeys
```
c V exp(−C/h) ≤ sup max{−H_t(b),0} ≤ C V exp(−c/h).
```
The lower bound uses three complete phases, can have all local a strictly positive, and is cubic-symmetric at zero field. The upper bound actually gives a necessary volume budget on Hall activity:
```
H_t(b) ≥ (1/4)∫a − C V exp(−c/h).
```
Thus if all activity resides on a phase whose Hall activity is uniformly comparable to its full amount of Ohmic contrast, arbitrarily small total volume does not circumvent the small-contrast sign obstruction. Constants are absolute; no sharp constants or manufacturing-volume specifications are claimed.

## Dilute upper bound

In the companion's Helmholtz argument for G_0=I+D, the forcing is (σ−1)I with L^p norm ≤C h V^(1/p). Take p=c_0/h so that the Neumann estimate gives ∥D∥_p≤(1/64)V^(1/p) (or any sufficiently small fixed multiplier by choosing c_0); here all matrix entries are bounded simultaneously with fixed-dimensional constants. For B_0={|D|>1/8}, Markov and integration give
```
|B_0| + ∫_(B_0)|D|² ≤ C V exp(−c/h).
```
The complement has b·cof(G_0)^T b≥1/2. Hence H_0≥m/2−CE and ∫a|G_0|²≤C(m+E), m=∫a, E=V exp(−c/h). At finite t the exact skew identity and the L² corrector perturbation from the companion cost at most C(t+t²)(m+E), giving the bound. For example if a≥c_0(σ−1)/h pointwise for fixed c_0>0, then ∫a≥c_0∫(σ−1)/h. In this special case one may use a stronger forcing support proxy in the same estimate: since 0≤(σ−1)/h≤1, its p-th moment is at most its first moment. Substituting that first moment for V in this proof proves nonnegative H_t for sufficiently small contrast, without a volume cutoff.

## Cubic localization lower bound

Let a centered cube P of volume V lie in the unit torus. Inside P fill it at finer scales with the cubic three-phase material from the companion's construction; outside take σ=1 and a=0 before the positive common shift. The volume fraction of Ohmic inhomogeneity is at most V regardless of the interior phase proportions. The exact group symmetry can be maintained by tiling into small cells invariant under signed coordinate permutations. Equivalently use a reference periodic cube motif restricted to P and take its period arbitrarily small; boundaries have zero measure and the orientation symmetry is exact with a centered motif. For V=1 the interior construction alone applies.

At the cell homogenization limit inside P, the zero-field conductivity is a scalar κ in [1,1+h] because the motif is cubic. Its weak Hall conductivity derivative is q I with q≤−c μ, where μ≥exp(−C/h) is its internal target volume; and its internal target summed electric energy for any imposed field e is at most C μ |e|² by the companion's target construction. Outside P conductivity is one and activity zero. Let Ḡ be the macroscopic matrix corrector of this coarse two-region Ohmic composite. Testing each column's equation with its periodic potential gives
```
∥Ḡ−I∥_2≤C h sqrt(V),
∫_P |Ḡ|²≤C V,    ∫_P |cof(Ḡ)−I|≤C h V.
```
The first estimate uses the forcing supported in P, and the last uses the quadratic cofactor expansion with Cauchy–Schwarz on P. The weak axial Hall derivative in the coarse limit is q∫_P b·cof(Ḡ)^T b. Its multiplying factor is V+O(hV)>V/2, so the reversal is at least c μ V. The microscopic total target energy in that limit is at most C μ V by the imposed-field target bound in the interior and ∫_P|Ḡ|²≤CV.

The weak derivative and target energy pass to sufficiently fine finite-period realizations by independent target-only perturbations and uniform small perturbation remainders, as justified in the companion. At each fixed h,V choose such a realization. Its total target volume is comparable to μV, its weak axial response uniformly ≤−c μV, and the target energy bound ensures the exact skew correction at finite t is O((t+t²) μV). Reducing fixed t_0 yields negative response throughout this field range. To make every a strictly positive while keeping a≤1, use initial activity (1/2)1_T and add a constant a_0>0 chosen smaller than a fixed multiple of μV. The constant skew shifts the effective axial coefficient exactly and does not change the Ohmic support of volume at most V. This yields the stated matching dilute order. For actual resistive sign along a cubic axis use the same block-inversion argument as in the companion. No finite-scale separation uniform in V is inferred.

Run `python3 check.py | cmp - replay.txt`. The replay checks exact arithmetic consequences of the geometric target-volume scaling and cofactor perturbation in discrete examples. The universal estimates and construction remain variational; this does not reproduce an experiment.
