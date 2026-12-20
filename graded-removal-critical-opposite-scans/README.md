# Opposite-face bending scans at the exact meeting cut, and with an uncut gap

Author self-check. Same matched-coupon linear beam/eigenstrain model as the [overlap theorem](../graded-removal-two-sided-overlap/README.md); preexisting etch uncertainty context [here](https://doi.org/10.1016/j.ijmecsci.2006.07.002). No apparatus or specimen claim. This note treats **two different edge cases** rather than saying nonzero overlap is logically necessary for recovery.

* **Meeting at one interior cut**: exact left and right bending traces ending at the same cut c, with positive C² modulus near that cut, still determine the absolute original stiffness moments, hence the full modulus and balanced stress with both free-curvature traces. One-sided bending jets through order three are used in place of the three-cut overlap calibration.
* **Positive uncut gap**: if left-prefix data only reach t≥c_+ and right-suffix data only reach t≤c_- with c_-<c_+, no amount of exact bending, free-strain, or free-curvature data of those kinds within the two scanned ranges recovers the whole profile. Compactly supported perturbations of modulus and stress within the gap can preserve all these observations and all original section stiffness moments.

The contact case makes a stronger smoothness assumption than the continuous-modulus positive-overlap theorem. We do not claim a sharp noise exponent at the touching cut, or settle identifiability there for merely continuous E.

## Single-cut jet calibration

Use D_L,D_R, total D_0, Δ=D_0−D_L−D_R, p=√D_L′, q=√(−D_R′), H=1/p+1/q, and K=(p+q)^2/Δ. Mathematical prefix and suffix rigidities are defined on both sides of the common cut by the unknown true profile, but only their corresponding measured one-sided traces are used below. Positive C² E ensures the required jets at the cut equal their calibrated one-sided limits. Write r=√E, β=r′/r, δ_L=t−μ_L=p/r, δ_R=μ_R−t=q/r. Differentiating the stiffness centroids gives

    p′/p=β+r/p−E/A_L,
    q′/q=β−r/q+E/A_R,
    K=E(1/A_L+1/A_R).

Therefore at the cut

    r=[p′/p−q′/q+K]/H,     β=r′/r,
    A_L=r²/[β+r/p−p′/p],   A_R=r²/[q′/q−β+r/q].

To compute r′ differentiate the displayed quotient before evaluating at c: its numerator derivative is (p″/p−(p′/p)²)−(q″/q−(q′/q)²)+K′; K′ uses Δ′=q²−p², p′ and q′. This needs only D_L,D_R and their jets through order three on their respective sides. Reconstruct μ_L=c−p/r, μ_R=c+q/r, and A_0=A_L+A_R, B_0=A_Lμ_L+A_Rμ_R. With these exact full-section stiffness moments the previously proved nonsingular backwards equations recover both scanned halves; the free curvature equations recover their stresses. The halves cover the specimen including the meeting value by continuity.

For a conditional noisy bound one can assume common C^(2,α) bounds on E, C^α on stress, E uniformly positive, and the cut uniformly away from both faces. Then all physical denominators at the meeting cut have uniform positive bounds. Regularized one-sided derivative estimates for D∈C^(3,α) give errors O(ε^(α/(3+α))) for the needed jets and hence the missing moments. Backwards continuous dependence and the earlier stress formula give this same joint **upper** error bound. We have not shown it to be minimax sharp; the entire left/right curves might permit a better method than this local jet inversion.

## Gap obstruction

If c_-<c_+, every observed retained section includes a compact interior support in (c_-,c_+). Take a small nonzero modulus perturbation there with zeroth, first and second depth moments zero (a third derivative of a smooth compact bump), and optionally a nonzero stress perturbation with zeroth and first moments zero (a second derivative). Then all retained measured moments A,B,C,S_0,S_1 are exactly unchanged, so both rigidities and both released deformation traces agree over all measured depths, while true profiles in the gap differ. Original force/moment balance and positive elastic modulus are preserved. Endpoint calibrations of the material are also unaffected. This impossibility remains even at perfect read accuracy.

Reproduce the exact nonconstant example E(t)=t+1/2 at c=1/2 using `python3 check.py | cmp - replay.txt`. The test computes jets algebraically, not by finite differencing a profile.
