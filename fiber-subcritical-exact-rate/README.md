# Exact rare-event rate on the stiff side of first-trigger failure

Author self-check for the same [finite loading-device, global-sharing bundle](../fiber-elastic-device-first-trigger/README.md). [Roy and Ray](https://arxiv.org/html/1412.1211) distinguish collapse triggered by the first fiber from eventual failure and explore finite-size behavior. Here the object is the fixed-subcritical logarithmic rate for first-trigger **full collapse**, not the global strength distribution or a fit to those simulations. The formula complements the independent [critical-window bounds](../fiber-critical-frame-window/README.md) but does not prove a uniform matching moderate-deviation estimate.

## Result and the two trigger regimes

Raw thresholds are i.i.d. uniform on [a,b] with w=b−a<a, M=a/w>1. Let m=1+κ be fixed and m>M (the stiff side). Independent geometric offsets may be zero or the bounded O(N⁻¹/²) family of the prior notes. Then
     
     lim_(N→∞) −log Pr(B_N=N)/N = I_m > 0 .
     
The typical first trigger conditional on that rare full-collapse event concentrates exponentially near
     
     T_* = max(a, b(m−1)/m).
     
Thus for M<m≤M+1 the rare event still typically initiates near the original lower endpoint; for m>M+1, the failing ensemble is atypically missing its weaker fibers and initiates **later**. This is a conditional selection effect, not an increase in unconditional first-failure load caused by an active mechanism.

Define (r_T(t)=m(1−T/t)). Select a contact endpoint s as follows.
     
* If m≥M+1, use T=T_*, s=b; the optimized density is m T/t² on [T,b] and zero below T.
* If M<m<M+1, use T=a. The contact endpoint s∈(T,b) is the smaller root of ((m−1)s²−2mTs+mTb=0). The optimized density is m T/t² on [T,s], constant m T/s² on [s,b], and zero below T.

In either case (I_m) is the relative entropy of that density against the uniform raw threshold law. In the first case this simplifies to
     
     I_m = log(wm/T_*) − 2 + 2(m−1)log[m/(m−1)] .
     
In the second case put r=T/s and p=m(1−r). Then
     
     I_m = p log(wm/T) − 2m[1−r+r log r] + (1−p)log(wmT/s²) .
     
In particular as m=M+δ decreases to the threshold from above,
     
     I_(M+δ) = δ³/(12 M²) + O_M(δ⁴) .
     
The rate therefore meets the Nδ³ scale in the [critical window](../fiber-critical-frame-window/README.md) at the level of powers; this is a sequential fixed-δ rate statement.

## Why a relative-entropy problem is exact

In units of fiber stiffness, if the first actual threshold is T_N and the normalized stiffness is m−1, the imposed fixed-total-displacement level is N m T_N+O(1). At elongation t in the given bounded strain window, the surviving-force-plus-device curve is (N t[m−F_N^{act}(t)]+O(1)), where (F_N^{act}) is the empirical actual-threshold distribution. The deterministic O(1) remainder follows from the uniform O(N⁻¹) per-fiber correction; counts of actual and raw thresholds are bracketed by raw counts at t and t−C/N.

If an entire first burst occurs, then at any intermediate t with some survivors still above t the surviving curve must be at or below the imposed level (otherwise stable arrest precedes the next threshold). For a weak subsequential limit (F,T) of the raw empirical measures and first thresholds, this implies support on [T,b] and
     
     F(t) ≥ min(1,r_T(t))     for T≤t≤b.
     
Check it first at continuity points with F(t)<1, where a positive mass of survivors remains, and extend by right continuity. If F(t)=1 it is automatic. The closed set of all such feasible pairs on this compact domain projects onto a compact set of empirical-law limits. Support restriction also passes to the limit since T_N differs from the raw minimum by O(1/N). Sanov's upper bound, applied to arbitrarily small closed neighborhoods of the projected feasible laws, gives log rate at least their minimum relative entropy. No uncountable-event conditioning or assumed continuity of the empirical minimum is needed.

For the reverse inequality take the optimized absolutely continuous law on [T,b], and compress its support towards T by the affine map t↦T+(1−ε)(t−T). Its entropy against the original uniform law increases by exactly −log(1−ε). Its lower endpoint is T, its initial density is strictly above m/T, and its CDF strictly exceeds the arrest boundary everywhere up to its new upper endpoint (before saturation). The Poisson first-trigger limit and finite-to-macroscopic bridge in the [earlier proof](../fiber-first-trigger-macroscopic/README.md) apply with service width T/m: density only has to be continuous and positive near T, the geometric shifts remain bounded O(N⁻¹) as in the device note, and the strict gap replaces the uniform-law far-from-edge condition. This gives a positive bounded-away-from-zero probability of complete first-burst collapse **under each fixed compressed law**. Under this tilted law the log density ratio per particle converges to its entropy by the law of large numbers, and the offset law is unchanged; change measure back to the uniform law and then take ε↓0. This proves equality of the exponent. The same compact-set upper bound away from the unique optimal T, together with the attained rate lower bound, proves exponential concentration of the initiating threshold conditional on collapse.

## Solving the entropy minimization

Fix T<b. The lowest concave majorant of the arrest boundary, with CDF endpoints 0 at T and 1 at b, is obtained by following the concave r_T until either it reaches one (then stay one), or until a tangent reaches the terminal point (then follow that line). If r'_T(T)≤1/(b−T), the uniform law on [T,b] suffices and is optimal.

To verify the candidate, call it F_0 with density f_0. Where f_0 is positive, the entropy inequality against the candidate reduces to
    
     ∫ log f_0 (f−f_0) dt ≥ 0 .
     
In the support-clipped case any feasible measure is also confined to that support. The integration-by-parts boundary terms vanish because both have the same endpoints and mass. On the nonconstant contact interval F−F_0≥0 and log f_0 decreases; on a tangent interval the derivative of log f_0 vanishes. This proves the inequality. Strict convexity yields a unique finite-entropy minimizer at fixed T. The tangent equation follows from r_T(s)+r'_T(s)(b−s)=1.

It remains to optimize T. On the clipped-support range T≤b(m−1)/m, substitution t=Tz into the density gives I(T)=log(wm/T)−2+2(m−1)log[m/(m−1)], decreasing strictly in T. On the tangent range differentiate the contact and tail integrals (their moving-boundary terms cancel), and use the mass derivative to obtain I'(T)=(m/T)(2T/s−1)>0, since s≤b<2a≤2T. On the remaining uniform-law range I(T)=log(w/(b−T)) increases strictly. The formulas meet continuously at their interfaces. This proves T_*, its uniqueness, and the two expressions above. For the cubic expansion, s/a−1=δ/(2M)+O_M(δ²). The density perturbation relative to the uniform density over the short contact interval, in coordinates z=t/a−1, is δ/M−2z+O_M(δ²); on the tangent tail it is O_M(δ²). The quadratic entropy term is therefore ((M/2)∫₀^{δ/(2M)}(δ/M−2z)² dz=δ³/(12 M²)), with remaining terms O_M(δ⁴).

## Replay

`python3 check.py | cmp - replay.txt` compares the formula with direct numerical integration, verifies the selecting cutoff across the two regimes, and tests the cubic coefficient. It is a formula check, not a real rare-event experiment. The calculation requires the uniform raw threshold law and linear device; no spatial failure, dynamical intervention or dimensionful material threshold is inferred.
