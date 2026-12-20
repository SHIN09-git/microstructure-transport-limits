# Two boundary feedback scans remove the chemical amplitude gauge

Author-checked research note; not peer reviewed. Extend the [one-sided Green inverse classification](../miec-one-sided-complete-chemical-gauge/README.md) to two distinct labeled boundary shunts, using only electrical impedance. The assumptions are those of the heterogeneous electroneutral two-rail model: each calibrated relative-rail shunt adds only its own boundary quadratic term and leaves the forcing, other contacts, storage and ohmic baseline unchanged. These are mathematical controls, not a claim of device feasibility.

Suppose the electrical chemical forcing F is nonzero. Take a baseline spectrum, two nonzero shunt strengths at the left, and two at the right, each separately. **These five exact spectra determine both chemical Robin coefficients, the resistance length and the resistance-coordinate storage profile.** A simultaneous two-end measurement and direct chemical observation are not necessary for this form identification.

### Why the two separate scans suffice

For a regular separated one-dimensional Robin problem, an endpoint value of any eigenfunction is nonzero by ODE uniqueness. Hence each endpoint cross transfer L_j(s)=G_jᵀ(A_s)^{-1}F is not identically zero when F≠0, since its signed modal residues cannot all vanish. The [rank-one feedback identity](../miec-electrical-chemical-feedback-inversion/README.md) then obtains the two calibrated diagonal Green functions m_L,m_R from the two scans.

Two chemical forms sharing m_L are already related by the complete harmonic-amplitude and spatial-coordinate gauge. Normalize h(0)=1 and use resistance coordinate y, so h(y)=1+βy. The right calibrated self Green of the transformed model is the original m_R divided by h(R)². Equality of the measured right DC Green value, which is positive, forces h(R)=1 and hence β=0. Therefore the two data sets determine the chemical form in resistance coordinates, leaving only the ordinary physical-coordinate gauge. The same argument shows that, if m_L is already known, one independently calibrated number m_R(0) breaks the amplitude ambiguity.

### Residual ambiguity in carrier fraction and its remedy

Either scan gives L_j². As an analytic function it gives L_j up to global sign, and the now-known form gives the associated F up to sign by endpoint cyclicity. This determines the resistance-coordinate derivative of t and the end mismatches up to the same sign, and leaves an additive constant. The electrical baseline B determines only the two roots of K m(1−m)=B+Y(0), with K=R+Q_L+Q_R. Thus, in the generic unrestricted case, either sign of F and either complementary mean may yield admissible fractions; positivity can remove some candidates. Rail exchange flips both the centered profile and the mean simultaneously. An additional independent **mean** measurement and one signed cross observation together remove both ambiguities. The calibrated DC carrier-selective data of the [series intervention](../carrier-selective-miec-resistance-intervention/README.md) can supply the mean, subject to its separate assumptions.

For an exact illustration of why the mean measurement matters, choose known constant A,c,Q and let t₁=m+f and t₂=(1−m)+f for the same small nonzero centered smooth f, with matched ends. Both have exactly the same chemical form, signed forcing and cross responses. Their electrical baselines agree because the means are complementary. They are not a rail exchange of each other (that would also negate f). The zero-forcing manifold is excluded from the five-spectrum theorem: if F=0 the shunts expose no change at all.

This is exact analytic uniqueness in a resistance coordinate, not finite-band numerical stability or determination of raw fields separately in physical space.

Replay: python3 check.py | cmp - replay.txt. The checker verifies that the one-sided example's right DC Green value changes by the claimed factor.
