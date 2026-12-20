# Sharp recovery rates at a commuting-composition symmetry line

Author-checked research draft; no independent review and no real data fit.

The [multicomponent linear inverse](https://github.com/SHIN09-git/microstructure-transport-limits/tree/d541b8041cc07bf3bc09049df094297fec4bed4e/spinodal-multicomponent-linear-inverse) uses a uniform gap in the simultaneous symmetrizer calculation. That gap vanishes on a symmetry line where two measured responses commute; it is natural to ask whether the whole composition law nevertheless remains stably recoverable. We give sharp rates across a fixed line in a two-independent-composition model with globally nondegenerate thermodynamic Hessian. No specific alloy is assumed to have exactly this crossing or measured vanishing order.

## Class and rates

Use the normalized matrix model A=MK, B=MH, S=M⁻¹, H=D²f on U=(−1,1)² in centered independent coordinates, with positive bounded M,K, Lipschitz M,H bounded uniformly, and both singular values of H bounded away from zero in the whole region. Two wave numbers yield full response matrices A,B at each composition as in the previous work. The integrated normalization ∫tr S is fixed and known. Drop uniform irreducibility and instead impose for symmetric trace-zero T the pointwise estimate
```
|x|^a ||T|| ≤ C [||TA−AᵀT|| + ||TB−BᵀT||],     a≥1,
```
where x is distance in the first composition coordinate from the symmetry line x=0 (sign dropped). The estimate may degenerate completely on that line. Distinguish two measurement-error norms on the **effective** matrices A,B, not raw image bright-field errors:
- Uniform error ε over U: constitutive L² uncertainty has exact order ε^(3/[2(a+1)]).
- L² error ε over U: constitutive L² uncertainty has exact order ε^(3/(2a+3)).

Constants depend on fixed constitutive-prior bounds and the known gap order. Upper estimates hold generally in this class; sharpness is exhibited within it for integer a≥1, and for arbitrary real a≥1 with the permissible Lipschitz off-diagonal choice |x|^a. No higher smoothness of that choice across x=0 is used. Exact data give uniqueness up to the chosen scale despite the whole line of pointwise degeneracy.

## Upper bounds: compare the locally reconstructed metric across the line

For two feasible constitutive models let s=tr S₂/tr S₁ and F=S₂−s S₁. The pointwise gap assumption and the simultaneous symmetrizer equations give |x|^a ||F|| bounded by a constant times the local A,B discrepancy, as before. Also F is uniformly Lipschitz, because mobilities and their uniformly positive inverses are so and trace denominators are bounded away from zero. This controlled regularity is what carries information across the line; a fieldwise uniform gap is not assumed.

For uniform response error, split at distance r. Outside, ||F||≤C ε |x|^(−a); inside, compare along the x coordinate with the value at x=r, using Lipschitz continuity to get ||F||≤C(ε r^(−a)+r). Squaring and integrating over U gives ||F||₂≤C[ε r^(1/2−a)+r^(3/2)] (the same constants account for model differences of size 2ε). Set r≈ε^(1/(a+1)).

For L² response error, outside the strip ||F||₂≤C ε r^(−a). Inside, for each second-coordinate value and |x|≤r, average the inequality |F(x,y)|²≤2|F(u,y)|²+C r² over u∈[r,2r] in the observed region. Then integrate x,y: the inside squared norm is bounded by a constant times the neighboring strip squared norm plus O(r³), and ||F||₂≤C[ε r^(−a)+r^(3/2)]. Optimize r≈ε^(1/(a+3/2)). These bounds use no derivative of noisy response matrices.

Finally E=H₂−sH₁ and K₂−sK₁ are controlled in L² by F and the same data error. Because H is nondegenerate throughout U, the [negative-norm Hessian argument](https://github.com/SHIN09-git/microstructure-transport-limits/tree/d541b8041cc07bf3bc09049df094297fec4bed4e/spinodal-multicomponent-linear-inverse) controls s minus its global mean by ||E||₂; it uses the uniformly invertible pointwise differential compatibility map of the Hessian, which has **not** degenerated here. The integral scale normalization controls that mean. Hence the same rates hold for M,K,H jointly (and for f in H² modulo affine). If Hessian rank fails along the same line the conclusion does not follow from this proof.

## A physical-form coefficient family attaining both exponents

Take M₁=I, H₁=diag(−1,2), K₁=[[3,g(x)],[g(x),4]] with g(x)=|x|^a/5 (one may use x^a for integer a). For small r choose s_r(x)=1+d₀ r ψ(x/r), where ψ is a fixed nonzero smooth compactly supported mean-zero bump on (−1,1), and d₀ is small enough for positivity. Put
```
S₂=diag(s_r,1),    H₂=S₂ H₁,    K₂=(S₂ K₁+K₁ S₂)/2,    M₂=S₂⁻¹.
```
All uniformly bounded positive matrices stay in their admissible cones; H₂ is an actual Hessian because its first diagonal entry depends only on x and the second is constant. The H trace-regularity hypothesis extends across the line; mean-zero ψ preserves ∫tr S. Both B observations are exactly H₁. The A difference is an off-diagonal change of size comparable to |g| |s_r−1|, confined to a strip of width r. Its uniform size is O(r^(a+1)) and its L² size O(r^(a+3/2)), whereas M,H change by order r^(3/2) in L². A common noisy record (midpoint of the two A matrices with B unchanged) establishes the lower bounds. The normalized symmetrizer gap in each model has the required order: B, diagonal with unequal entries, controls the offdiagonal component of any trace-zero T; the sum of the two A offdiagonal entries is comparable in magnitude to |g| and controls its remaining diagonal component modulo the already controlled term. At x=0 both response pairs really commute. No term amplifies noise through an unobserved thermodynamic rank loss.

Run `python3 check.py | cmp - replay.txt` with SymPy for exact constitutive comparison and gap coefficients. This result is an inverse rate across a specified composition crossing, not a proof of that crossing's order in a material or a finite microscope measurement.
