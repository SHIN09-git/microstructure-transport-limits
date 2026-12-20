# A bounded-noise four-reading rejection of time–temperature superposition

Author-checked research note; not peer reviewed. The [two-phase rigidity theorem](../viscoelastic-two-phase-time-temperature-rigidity/README.md) gives a shift-invariant endpoint product. Here two calibrated dissipation readings per temperature enclose that product with deterministic error bars. The bound uses a certified enclosing **rate** interval; it does not assume or fit a particular number of modes.

For a passive scalar modulus
     
    F(s)=F(0)+∫ s/(s+λ) dμ(λ),        supp μ⊂[r_min,r_max]⊂(0,∞),

let L=∫λ^{-1}dμ denote its low-frequency slope, B=∫λ dμ its high-frequency deficit coefficient, and W=∫dμ its total relaxation mass. Exact horizontal master-curve scaling preserves I=LB. The preceding [internal-variable enclosure](../multiple-viscoelastic-rates-intrinsic-residues/README.md) supplies r_min,r_max in the appropriate local phase model; other certified bounds also work.

### Rigorous two-frequency intervals

For D(ω)=Im F(iω), the tilted masses are

    L_ω=D(ω)/ω =∫ λ/(λ²+ω²) dμ,
    B_ω=ω D(ω) =∫ λ ω²/(λ²+ω²) dμ.

They satisfy L_ω≤L≤[1+(ω/r_min)²]L_ω and B_ω≤B≤[1+(r_max/ω)²]B_ω by direct comparison inside the integrals. Suppose the low and high frequency readings y_l,y_h have known additive error ≤η. Then valid intervals are

    L ∈ [max(0,y_l−η)/ω_l, (1+(ω_l/r_min)²)(y_l+η)/ω_l],
    B ∈ [ω_h max(0,y_h−η), (1+(r_max/ω_h)²) ω_h(y_h+η)].

A negative upper noise endpoint contradicts this positive model rather than yielding a master-curve inference. Multiply the nonnegative interval endpoints to get the I interval. If the two temperature I intervals are disjoint, **no horizontal shift can superpose the two spectra**, even if the shift factor is entirely unknown. This test is one-sided: interval overlap is not evidence of equality. Under both unknown vertical scale and constant offset, one may first normalize by independently calibrated total mass W, obtaining the shift- and vertical-scale invariant LB/W²; that extra endpoint calibration is not part of the four readings.

### Error scaling when the two ends are accessible

For η≤W and accessible frequencies, choose ω_l=r_min(η/W)^{1/3} and ω_h=r_max(W/η)^{1/3}. The low bias is at most W ω_l²/r_min³ and the high bias W r_max³/ω_h²; the dissipation label errors in the two estimates are η/ω_l and η ω_h. Thus the endpoint moment errors scale as W^{1/3}η^{2/3}/r_min and r_max W^{1/3}η^{2/3}, respectively, and the product error is bounded by C(r_max/r_min) W^{4/3}η^{2/3} under these choices. This is an attainable error bound, not a minimax claim. If those frequencies are inaccessible, use the exact intervals at the actually accessible readings; no unsupported extrapolation is needed. These are calibrated complex-modulus dissipation channels, not arbitrary phase data.

### Exact synthetic rejection

Take F(s)=1+s/(s+1) at T₁, and F(s)=1+(1/2)s/(s+1)+(1/2)s/(s+4) at T₂. They have equal endpoints and the same enclosing [1,4] rate prior. At ω_l=1/10, ω_h=100, with η=1/10000 in each dissipation reading, the two rational I intervals are disjoint by the bundled exact calculation. This synthetic example is not a real material identification or a statement of achievable instrumental precision.

Replay: python3 check.py | cmp - replay.txt.
