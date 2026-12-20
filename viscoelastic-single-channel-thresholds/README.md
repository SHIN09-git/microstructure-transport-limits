# Storage-only and loss-only finite passive readout thresholds

Author-checked exact model; no experiment, priority or peer-review claim. Compare the [complex-readout threshold](../viscoelastic-complex-readout-threshold/README.md). Here n is the upper bound on the number of strictly positive modes, not the number of available experimental frequencies.

Put y=ω². For C(s)=C0+sum wj s/(s+rj) with C0,wj,rj>0, define S(y)=Re C(i sqrt(y)) and D(y)=Im C(i sqrt(y))/sqrt(y), at y>0. Thus

    S(y)=C0+sum wj y/(y+rj²)
    D(y)=sum wj rj/(y+rj²).

For any fixed set of distinct positive real measurement frequencies the sharp exact uniform thresholds are:
- **Storage alone:** 2n−1 when both plateaux are known, 2n when either one alone is known, 2n+1 when neither is known.
- **Loss alone:** 2n to determine the entire relaxation part, even when the total increment is known. Loss never identifies the additive constant C0 unless another datum supplies its level. If both endpoints are known, loss thus still needs 2n to determine the full response uniformly.

## Storage proof and sharpness

A difference S1−S2 over a common denominator has numerator degree ≤2n, one forced root y=0 for common C0, and one degree drop for common C∞. Root counting gives the three upper bounds. To see sharpness let Q(y)=product_{i=1}^{2n}(y+a_i) with distinct positive a_i, and P(y) the product of the sample factors (y−y_k), with one additional y factor if relaxed endpoints are common. For a common instantaneous endpoint choose the cases above at exactly one less sample than suffices, so deg P≤2n−1; otherwise deg P≤2n. At each y=−a_i, P has the same nonzero sign and Q' alternates. Write P/Q=P(0)/Q(0)+sum d_i y/(y+a_i) with d_i=−residue_i/a_i (matching poles and evaluating at zero). Split positive and negative d_i into two n-mode spectra with r_i=sqrt(a_i), and choose relaxed baselines positive with the required difference. This realizes the signed difference and all specified equalities, including joint plateau matching if requested. For an externally prescribed pair C0<C∞ with both known, rescale the signed difference to give the desired common increment and choose the common baseline; likewise for an externally prescribed single plateau choose the overall scale small enough so all relaxed baselines can remain positive. These counterexamples apply to fixed frequencies, not adaptive query lower bounds.

## Loss proof and sharpness with equal increments

A difference of two D functions has numerator degree at most 2n−1, so 2n distinct samples force identical D, hence identical positive weights and rates by residues. To defeat any set of 2n−1 samples y_k>0, put P(y)=product (y−y_k) and fix distinct positive b_i, i≤2n. Use Q_t(y)=product(y+t² b_i), with t>0 to be chosen. Since P(−t² b_i)<0 and Q'_t alternates, the partial-fraction coefficients c_i alternate with n positive and n negative. The corresponding difference of sum w is sum_i c_i/(t sqrt(b_i)). We can make it zero by scale selection:

    pi * sum_i c_i/(t sqrt(b_i))
      = integral_0^infinity P(y)/Q_t(y) * dy/sqrt(y).

The integral identity follows from the elementary resolvent integral for each finite partial fraction. Substitute y=t² v. After removing the positive factor t^(1−4n), the right side is a polynomial in t² of degree 2n−1; its constant term is negative (P(0)<0) times a positive moment and leading coefficient is positive. All required moments converge (largest integrand power at infinity is v^(-3/2)). The polynomial has at least one positive root by continuity. At that t the opposite-sign residues yield two different n-mode spectra with the same increment and the same 2n−1 loss readouts. Choose identical relaxed plateaux. The common increment may be set to any positive specified value by scaling the signed difference. Thus plateau calibration alone does not uniformly save a loss-only frequency.

Nothing here controls conditioning, near-coalescent rates, broad spectra, measurement units/bandwidth, or mixtures of storage, loss and direct plateau measurements. Exact fractions in the checker cover reciprocal roots where the loss construction's zero increment can be checked without solving a general polynomial. Run `python3 check.py | cmp - replay.txt`.
