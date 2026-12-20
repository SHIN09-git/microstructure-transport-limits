# Exact laminate design transition for maximizing emergent viscoelastic memory

Author-checked research note; not peer reviewed. This solves one concrete shape optimization in the [fixed-volume directional lamination closure](../viscoelastic-fixed-volume-directional-spectral-budget/README.md). Both scalar phases share the same relaxed modulus, normalized to one, and the same intrinsic relaxation rate r>0. Their positive local amplitude values are a≤b. Let f be the volume fraction of the lower-amplitude phase. The target is the **total effective spectral mass strictly slower than r**, not the creep at any selected time. No isotropy or prescribed finite geometry is imposed.

Define q=(1−f)/f, A=b(b+1), B=2ab+a+b, D=a(a+1), and

    G(z)=(b−a)² (z+z²)/(A+Bz+Dz²),    z≥0,
    z* = 0 if A≤B; otherwise sqrt(1+(A−B)/D)−1.

For distinct amplitudes, the optimal slower mass is

    f G(q)                      if q≥z*,
    f q G(z*)/z*               if 0<q<z*.

The first case is attained by a **simple normal laminate** at the specified volume fraction. In the second case a **rank-two laminate** is strictly better: its contrast measure has one atom at z* and one at zero. If a=b no geometry gives any emergent mass.

### Derivation

A unit inner normal laminate for contrast t∈[0,1) has low-phase fraction 1−t and M-mixture denominator D_m=t a+(1−t)b. Its emergent mass is

    H_t(1+M)−1−H_t(M)
      = t(1−t)(b−a)²/[D_m(D_m+1)].

This follows by subtracting the three harmonic means, or by the [static mass identity](../common-viscoelastic-rate-spectral-mass/README.md). In the fixed-volume contrast representation it is weighted by dν/(1−t), so the reward per unit ν is G(z) with z=t/(1−t). The probability ν/f has allowed mean E[z]≤q, and every such distribution is realizable in lamination closure.

For a<b, G is strictly increasing: after factoring the positive denominator and (b−a)², its derivative has numerator A+2Az+(B−D)z² with B−D>0. Its second derivative has sign of

    A(A−B) − 3AD z − 3AD z² − (B−D)D z³.

Thus A≤B gives concavity everywhere. If A>B the unique inflection changes convex to concave, and the maximum slope of a line from zero occurs at z*: the derivative of G(z)/z has sign A−B−2Dz−Dz². At that point the line is tangent and joins the concave portion (indeed G″(z*)<0 from the strict slope maximum). The smallest concave majorant is the straight line to z* followed by G. Any concave majorant must lie over that line between its two endpoints, so this description is exact. Jensen and monotonicity bound the best expected reward at q by this envelope. The claimed lamination measures attain it: pure concentration at q, or weights q/z* and 1−q/z* on z* and zero. No stronger distributional prior is used.

### Rational witness for the rank-two regime

Take a=1,b=3 and f=4/5. Then z*=√2−1>q=1/4. The simple series laminate gives slower mass 8/117. Even the nonoptimal rank-two choice z=2/5 plus zero, with mean exactly 1/4, gives 7/102>8/117. The optimized value is slightly higher. The sparse geometric design redistributes the available minority phase rather than adding a material phase. These are model bounds, not results for fixed manufacturing constraints or a general vector elastic composite.

Replay: python3 check.py | cmp - replay.txt.
