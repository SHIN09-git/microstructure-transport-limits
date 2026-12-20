# Finite grain-boundary films and zero-thickness interfaces have different weak-resistance slopes

Author self-check for a continuum film with scalar conductivity. [Alali and Milton (2013)](https://doi.org/10.1016/j.jmps.2013.08.022) derive the first-order thin-interphase formula for general phase geometries and intermediate conductivities. The fixed-contrast leading term here is a uniform-host special case of that picture, not a novelty claim. The contribution is a simple quantitative **joint** bound when the film contrast may diverge, and the associated noncommuting weak-resistance slope for polyhedral grain networks. Compare the [zero-thickness normal-resistance model](../grain-interface-dc-scaling/README.md) and the separate [prescribed in-face grade](../grain-junction-grading-cutoff/README.md); these are different physical models.

## Statement

Fix a finite planar-faced periodic network with face areas A_f and cell volume V, host conductivity σ>0. Let the film set S_δ be the δ/2 Euclidean neighborhood of the union of its faces, identified periodically. Its thickness is δ away from junctions. In S_δ put isotropic conductivity (σ/(1+σr/δ)), elsewhere σ, so that the normal *excess* resistance of an isolated planar film is r. Let (R^{film}_{δ,r}[q]) denote the effective resistivity in imposed mean-flux load q. Put s=σr and t=s/δ. Then, uniformly as δ and s tend to zero along arbitrary positive sequences,
     
     R^film_(δ,r)[q] = σ⁻¹|q|²
       + (r/V) ∑_f A_f [ (q·n_f)² + |q−(q·n_f)n_f|²/(1+t) ]
       + O_q(r sqrt(δ+s)).
     
Thus an ordinary isotropic film does not behave like a pure normal interface if r becomes small before δ. In the joint regimes:
     
* s/δ→∞ gives the zero-thickness normal fabric slope (V^{-1}∑A_f(q·n_f)^2).
* s/δ→0 gives the full area slope (V^{-1}∑ A_f |q|²).
* s/δ→t₀∈(0,∞) gives the stated weighted tangential contribution even in the first derivative-like term.
     
A cubic equal-area fabric in an axis direction therefore gives a whole-film first excess slope 3 times the zero-thickness normal slope in the s≪δ regime, and 2 times at s=δ. This is a fixed-geometry small-parameter statement. It does not claim uniform error at poor connectivity, a shrinking cell, or a universal physical junction thickness. It does not calculate the next r² log term for actual films.

## Geometry and affordable correctors

Use locally lifted face coordinates (y,z), y in the face, z signed distance, and a trim width (w=sqrt{δ+s}) in fixed cell units. For small parameters w≫δ. Polyhedral geometry allows a family of slabs |z|≤c w about the face interiors cut back by C w from all their edges, disjoint across faces. Remove from the core only an O(w) area collar on each face; the corresponding omitted film pieces have volume O(δw), including the O(δ²) junction overlaps. These facts follow by comparing shared edges at fixed angles and using the positive separation of nonmeeting closed face pieces. Choose each smooth tangential cutoff θ equal one on the trimmed core, zero near its boundary, with gradient O(1/w). Let P be the odd, continuous piecewise linear normal primitive, equal to z for |z|≤δ/2, taken linearly to zero outside the slit before the edge of the slab, and zero beyond. Thus |P|≤Cδ and outside the slit |P'|≤Cδ/w. The nonzero correctors below lie in those disjoint straight slabs and are exactly the indicated one-dimensional fields on their cores; other face films do not enter those interiors.

## Complementary upper bound

Set (α=t/(1+t)). For each face add to the constant flux q the curl of the vector potential (alpha(n_f×q)P(z)θ(y)) in three dimensions; the rotated scalar stream construction is identical in two dimensions. It is periodic, divergence-free with zero mean. In the core film its correction v is purely tangential (−α q_	au); in the core outside slit its amplitude is O(αδ/w), as are the cutoff-gradient components.

In units σ⁻¹, the excess complementary energy is (V^{-1}[int |v|²+tint_{S_δ}|q+v|²]), by the zero mean of v. In a core film the normal contribution is t|q_n|², and the tangential contribution is ([α²+t(1−α)²]|q_	au|²=α|q_	au|²). Replacing core area by full area costs O_q(s w) in the dimensionless excess; inside the trim the current energy density is O_q(t) above baseline since α²≤t and δ/w is small. The untrimmed film pieces have volume O(δw), giving the same error. Outside films the corrector squared cost is O_q(α² δ²/w), at most O_q(sδ/w)=O_q(s w). This trial gives the claimed upper bound.

## Potential-based lower bound with the same leading term

For a macroscopic potential gradient e, use the continuous primal corrector (phi=t(e·n_f)P(z)θ(y)) on each disjoint slab and zero elsewhere. With conductivity (σ(1−α1_{S_δ})), the dimensionless excess primal energy is
     
     −α∫_(S_δ)|e|² −2α∫_(S_δ)e·∇φ
       + ∫(1−α1_(S_δ))|∇φ|²
     
after using periodicity to cancel the unweighted cross term. In the core film (
ablaphi=t e_n n_f), giving leading contributions respectively (−t |e_n|²) and (−α |e_	au|²). In trimmed film pieces, the weighted normal-square bound (t²/(1+t)≤t), and the cutoff-gradient bound tδ/w together give total error O_e(s w); in particular using an unweighted t² bound inside the film would lose the large-contrast uniformity. Outside films the cost is O_e(s²/w)≤O_e(s w). Hence the primal energy is at most (σ|e|²−(σδ/V)∑A_f[t |e_n|²+α |e_	au|²]+O_e(σ s w)).

For the exact effective conductivity K use (q^T K^{-1}q≥2e·q-e^TKe). Take e=q/σ and the restricted trial upper bound just obtained for (e^TKe). The resulting lower bound on R matches the complementary upper bound. This reasoning does not assume that q is a principal direction.

## Readout implications and exact planar check

For a single parallel film and q tangent, the exact arithmetic laminate conductivity is (σ[1-f+f/(1+t)]), where f is the film volume fraction. Its small-thickness excess reproduces the tangential term; the pure normal-interface prediction in that direction would be identically zero. For q normal the series-resistance formula is exact and the slope is r times the area density. These checks also show why the uniform joint rule cannot be obtained by simply adding r to an already homogenized scalar value.

Run `python3 check.py | cmp - replay.txt` for the exact finite laminate and equal-fabric checks. No experimental film data, true boundary widths, or practical measurement precision are inferred.
