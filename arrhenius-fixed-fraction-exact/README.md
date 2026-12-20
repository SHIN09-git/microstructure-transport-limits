# Exact fixed-fraction activation bounds and inverse phase-volume intervals

Author self-check; no lab data, refit, or peer review. Strengthens [the geometry-independent brick-layer envelope](../arrhenius-grain-bound-universal/README.md) for independently known volume fraction of two positive scalar transport phases. Motivation is [Heinz et al., Acta Materialia (2021) 116940](https://doi.org/10.1016/j.actamat.2021.116940), whose grain-boundary fraction is defined by a series-path approximation. The result is directional and in homogenized periodic closure, without an isotropy, grain-shape, manufacturing or percolation restriction.

## Sharp conditional weight bounds with fractions known
Fix a>b>0 and phase b volume p∈(0,1), in any dimension at least two. Prescribe K between the harmonic and arithmetic means H(p) and A(p), with H(p)=ab/[b+p(a−b)] and A(p)=a−p(a−b). Put q_b=(a−K)/(a−b), q_a=1−q_b. The exact range of b-phase dissipation fractions in aligned laminate closure, with that K and p, is
    b q_b²/(K p) ≤ θ ≤ 1 − a q_a²/[K(1−p)].
These inequalities are independently direct from phase-wise Cauchy–Schwarz in the companion. For necessity transport is along e with arbitrary periodic geometry. For sufficiency explicit rank-two laminates attain the two boundaries:

* Lower bound: make a series block normal to e with internal b volume p₀∈[p,1] and place it in parallel with pure a, using block proportion p/p₀. The target effective coefficient is
      K=a−p a(a−b)/[b+p₀(a−b)],
  spanning [H(p),A(p)] monotonically. The b phase occurs only in the series block and its field is constant parallel to e; equality holds in its Cauchy estimate.
* Upper bound: make a series block with internal a volume f₀∈[1−p,1] and place it in parallel with pure b, using block proportion (1−p)/f₀. Then
      K=b+(1−p)b(a−b)/[a−f₀(a−b)],
  again spanning [H(p),A(p)], with constant field in phase a. This saturates its Cauchy inequality. 

The outer parallel strips are normal to a transverse coordinate, and the constituent homogenized tensors are diagonal in axes including e, so the e-directed effective coefficient is the asserted arithmetic combination. To realize all intermediate values combine these two extremal laminates in a further coarse parallel mixing: both already have the same p and K, so θ mixes linearly. The weights converge in the rank-separated limit, not just K at the reference parameters; use pointwise convergence of effective quadratic minima as a function of phase values and convergence of concave-function gradients at the differentiable nested-laminate formula, as in the [multiphase note](../arrhenius-multiphase-porosity-region/README.md). Thus the claim is an exact feasible interval in closure, not a generic microstructure parametrization. 

## Inverse: what volume fraction can that measured slope support?
At any temperature with independently known distinct barriers, infer θ=(E_eff−E_a)/(E_b−E_a) from the local differential slope. For b<K<a and 0<θ<1 the exact admissible range of p (again in aligned laminate closure) is
    b q_b²/(K θ) ≤ p ≤ 1 − a q_a²/[K(1−θ)].
An empty interval rejects the fixed two-phase scalar idealization (assuming uncertainties were propagated). A nonempty interval is already compatible with the prior Wiener harmonic/arithmetic constraints: the two Cauchy inequalities imply Σ_i a_i q_i²/f_i≤K with f_b=p, f_a=1−p. In turn by weighted Cauchy
    H(p) ≤ Σ_i a_i q_i²/f_i,  
    K² ≤ A(p) Σ_i a_i q_i²/f_i,
since Σq_i=1 and Σ a_i q_i=K. Hence every p in that interval satisfies H(p)≤K≤A(p), and the fixed-p construction proves sufficiency. The same interval can be compared to an *independently measured volumetric* grain-boundary fraction (with uncertainty); the line fraction extracted in a series-path model is not automatically that three-dimensional quantity. Isotropic requirements can shrink this interval; the existence examples are aligned.

For a synthetic comparison using the primary article's rounded 10 nm fitted phase numbers at 300 °C, take hypothetical effective σ=.16 S/cm and differential activation .25 eV, with phases .26/.007 S/cm and .20/.35 eV respectively. The compatible b-phase volume interval is about .02050–.10857. These phase numbers are fitted rather than independent calibration; this is not evidence for that range in any particular published specimen. An interval slope across temperatures should be corrected/bounded as in the companion before using pointwise inverse bounds.

## Reproduce
python3 check.py checks exact rational internal fractions, target K, equality cases and dual inversion on a grid of fixed p,K examples. The homogenized realization and the scalar-slope relation are analytic.
