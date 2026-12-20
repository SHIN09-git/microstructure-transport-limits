# Electrical impedance loses spatial modal signs in a heterogeneous mixed conductor

Author-checked research note; not peer reviewed. In the same one-dimensional electroneutral two-rail model as the [weighted dispersion identity](../heterogeneous-miec-chemical-dispersion-variance/README.md), even all exact electrical frequencies can leave distinct carrier-fraction profiles, despite known chemical diffusion operator and calibrated contacts in its boundary form. The ambiguity below is not a carrier exchange, spatial reflection or coordinate reparameterization.

### Exact continuous pair

Take x∈[0,2], A=c=1 and Q_L=Q_R=1. Then the chemical operator is the Robin Laplacian L₀ with outward derivative plus boundary value zero. Let φ₁,φ₂ be its first two *even-about-midpoint* normalized eigenfunctions (cos(k_j(x−1)), with k tan k=1 on successive positive intervals). For a small ε>0 define relative-fraction profiles

    t_±(x) = m + ε ∫₁ˣ [φ₁(y) ± φ₂(y)] dy,        m=2/5.

Set S=1/[t_±(1−t_±)] and split it by t_±, so that A stays exactly 1. Choose a_L=t_±(0), a_R=t_±(2) and partial contact sums Q_j=1. For sufficiently small ε all conductivities and partial contacts are positive. The **sums** Q_j are held fixed, not the individual resistances.

The electrical forcing F is now integration against ε(φ₁±φ₂), since endpoint terms in F cancel after integration by parts. The scalar dispersive response is exactly

    Y(s) = ε²/(λ₁+s)+ε²/(λ₂+s)

for both specimens. Their weighted mean carrier fractions (bulk weight 1/A and end weights Q_j) both equal m by midpoint parity. Their weighted variances are both Y(0) by the preceding identity. Therefore the ohmic baseline is also the same: it is the weighted sum of t(1−t), namely the total weight times m(1−m) minus that variance. Thus the **full** Z(s) agrees, not simply its spectral portion or its arc height.

The profiles differ because only one of two linearly independent modal coefficients is sign-flipped. Reflection of x flips both coefficients (each derivative eigenfunction is even). Rail exchange changes the weighted mean to 1−m, and their combination does likewise. A monotone coordinate change preserving A=c=1 can only be the identity: under y=φ(x), c transforms to c/φ′. Hence the pair shares known operator and scalar impedance while losing genuine spatial information not explained by those transformations. This example refers to one fixed length and matching known chemical form, not to a fit across all lengths.

### One calibrated chemical channel restores the signs in this prior

More generally suppose A,c,Q_L,Q_R are known and the associated regular scalar Sturm–Liouville operator has a simple spectrum. A calibrated observation of the relative chemical potential v(x*) under the same current gives the cross transfer

    v_s(x*)/J = Σ_n φ_n(x*) F(φ_n)/(λ_n+s),

with eigenfunctions in the c-weighted inner product. For a generic fixed interior x*, every φ_n(x*) is nonzero (exclude the countable union of one-dimensional nodal sets). Exact full spectra then recover the **signed** F coefficients from its residues, including zeros, while plain electrical impedance only gives their squares. This identifies F as a form-dual functional by completeness in the form norm. Its primitive identifies t and both contact splits up to one shared additive constant: equality of F forces t differences to be constant in distribution, and then the endpoint coefficients force the same changes in a_L,a_R. The electrical baseline fixes the weighted mean up to the two roots m,1−m. One independently known local fraction or contact split removes that last ambiguity. This exact statement assumes access to a conjugate calibrated chemical channel and does not guarantee stable division by small mode overlaps or physical sensor feasibility.

Replay: python3 check.py | cmp - replay.txt. The checker brackets the two simple Robin rates and checks the exact sign-flip spectral identity in rational sample coefficients; the proof uses parity and spectral orthogonality.
