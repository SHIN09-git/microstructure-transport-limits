# Asymmetric mixed-conductor contacts: a compensating isospectral family

Author-checked research note; not peer reviewed. This extends the [symmetric inverse problem](../symmetric-miec-contact-identifiability/README.md) to two different resistive terminal pairs in the same electroneutral two-rail model. The charge/chemical transmission-line framework and physical terminal distinctions are classical; see [Bumberger, Nenning and Fleig, 2024](https://doi.org/10.1039/D4CP00975D). This note addresses the inverse map of one restricted circuit, not characterization of full real electrodes.

Retain S,t,A=S t(1−t),D=A/c. At side j∈{L,R} let Q_j be the sum of the two contact resistances, a_j=Rₑ,j/Q_j, Rₚ,j=Q_j a_j(1−a_j) and δ_j=a_j−t. Define

    X=√s, ℓ=L X/√D, α=A/√D,
    p_j=1/(αQ_j), w_j=δ_j²/α,
    v=(-δ_L,δ_R)/√α.

The frequency response after subtracting the high-frequency intercept L/S+Rₚ,L+Rₚ,R is

    Y_L(s) = vᵀ [ X [[coth ℓ, −csch ℓ], [−csch ℓ, coth ℓ]]
                     + diag(p_L,p_R) ]^{-1} v.

Indeed the outward endpoint chemical flux for the relative rail potential is the unnormalized first matrix with prefactor A√(s/D). The terminal flux relations add diag(1/Q_L,1/Q_R) and force the boundary vector (−δ_L,δ_R) times total current. The terminal voltage's excess term pairs this same force with the boundary potential. This gives the expression and confirms positivity on real s>0 when the two δ are not both zero.

### Information in exact spectra

Assume δ_L δ_R≠0 and p_L≠p_R (a generic subset; endpoint degeneracies are not classified here). At high positive s, all algebraic orders of Y_L agree with the rational function

    Y₀(X)=w_L/(X+p_L)+w_R/(X+p_R).

Its Laurent series uniquely identifies the unordered pairs (p_j,w_j) since both residues are positive and the poles are distinct. The first exponentially small term restores information not in those algebraic orders:

    Y_L(X²)−Y₀(X) = (4 v_L v_R / X) exp(−L X/√D) (1+o(1)).

Expand coth ℓ=1+O(e^{−2ℓ}), csch ℓ=2e^{−ℓ}(1+O(e^{−2ℓ})); the first inverse perturbation gives the displayed off-diagonal term, nonzero by assumption. Hence one exact spectrum identifies D and the relative sign of δ_L and δ_R, but not their simultaneous sign. Two thicknesses with the same contact and bulk parameters identify S and R_total=Rₚ,L+Rₚ,R by their high-frequency intercepts. Terminal exchange remains invisible in this scalar two-terminal measurement.

Put γ_j=w_j S/√D and ε_j=sign δ_j. Then

    (S/√D) R_total
     = Σ_j (1−γ_j)/p_j
       + [(1−2t)/√(t(1−t))] Σ_j ε_j √γ_j/p_j.

To obtain this, write δ_j=ε_j√(γ_j t(1−t)), Q_j=√D/(A p_j) and expand a_j(1−a_j). If the signed sum is nonzero, the equation uniquely determines t for a choice of simultaneous sign because its coefficient function is strictly decreasing. Thus generic data identify all parameters up to rail exchange and left/right exchange. Choose the reconstruction satisfying 0<a_j<1 for physically generated data; global label exchange preserves it. Unlike parameters from the algebraic asymptote alone, D and the relative sign are inferred using an exponentially small signal; this exact inverse is not uniform numerical stability.

If the signed sum vanishes, every admissible nearby t preserves R_total and the entire response at **every length and frequency**, by updating c=A/D and the contact splits and sums by these equations. The condition is equivalently Q_L δ_L+Q_R δ_R=0. Unlike the symmetric blind condition, the spectra here have genuine, nonzero chemical dispersion. Thus adding multiple thicknesses alone does not always break the ambiguity, even when a chemical arc is present.

### Exact rational example

Set S=4,D=1,p_L=1,p_R=1/2,w_L=1/16,w_R=1/64 with δ_L>0, δ_R<0. At t=1/2 use c=1, Q=(1,2), δ=(1/4,−1/8). At t=1/5 use c=16/25, Q=(25/16,25/8), δ=(1/5,−1/10). Both have positive contact pairs, R_total=21/32, the same normalized v, and identical responses for every L and s. The ionic transport fraction changes from 1/2 to 1/5. These are model design examples, not evidence that any published material is on this compensating manifold.

Replay: python3 check.py | cmp - replay.txt.
