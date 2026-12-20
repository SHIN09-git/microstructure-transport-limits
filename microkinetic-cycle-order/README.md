# Which electrochemical cycle information is missing from a complete steady polarization curve?

Author-checked ideal microkinetic theorem, not independently reviewed or measured. Motivated by the experimentally/microkinetically identified limitations of Tafel interpretation, for example [Shinagawa et al. (2015)](https://doi.org/10.1038/srep13801) and [Gibson et al. (2026)](https://doi.org/10.1007/s10008-026-06564-6). General linear admittance of multistep mechanisms is classical, e.g. [Electrochemical impedance of multistep mechanisms: a general theory](https://www.sciencedirect.com/science/article/abs/pii/S002207289700466X). We consider a restrictive **single, irreversible**, uniformly detected electron-transfer cycle and ask an exact structural question about its data. We do not analyze those authors' experimental traces or infer a real reaction pathway.

## Model and result

A site traverses n≥2 states in a directed cycle. Each transition contributes exactly one identical unit of faradaic charge. At dimensionless potential u its rate is a_i(u)=A_i exp(β_i u), A_i>0, with distinct real β_i and unit total site occupancy. A common unknown positive gain c multiplies site current (for example an unknown active population times a unit conversion). It is constant over bias and multiplies both AC and DC. No reverse current, parallel pathways, transport, adsorption-site interaction, uncompensated resistance, or background current are included.

The entire steady current curve determines the multiset of pairs (c A_i,β_i) and n, but leaves all directed cyclic orders indistinguishable. For n≥3 this is up to (n−1)! rates arrangements after circular relabeling. The **first high-frequency dispersive coefficient** of normalized faradaic admittance as a function of the bias recovers both the directed order modulo rotation and the unknown gain c. If at most n_max stages were allowed, any 2 n_max distinct exact DC bias values suffice in principle; after they determine the rates up to gain, any n distinct exact dispersive-coefficient bias values suffice. These are upper bounds in an exact model, not optimal experimental sample counts.

## Derivation

At steady state each edge has the same flux j=(Σ_i a_i^(-1))^(-1); the site occupies state i for fraction j/a_i. Thus I_ss=c n j, and

    1/I_ss(u)=(1/n) Σ_i exp(−β_i u)/(c A_i).

Distinct exponentials are independent and a nonzero combination of K real exponential terms has at most K−1 distinct zeros (divide by the smallest exponential and use Rolle induction). Thus the inverse current identifies the terms, including their number, from the indicated finite schedule. The independence from the predecessor permutation is exact, not just an ambiguity of a fitted local slope.

At complex frequency z the normalized perturbations v_i=δr_i/(j δu) of the transition fluxes obey

    z(v_i−β_i)=a_i(v_prev(i)−v_i).

Indeed z δp_i=δr_prev(i)−δr_i, and δr_i=a_i δp_i+jβ_i δu. The normalized linear faradaic admittance nY_F/I_ss equals Σ v_i. Expanding at large |z| gives

    nY_F/I_ss = Σ β_i + z^(-1) C_1(u)+O(|z|^(-2)),
    C_1(u)=Σ_i A_i exp(β_i u)(β_prev(i)−β_i).

The proof concerns the intrinsic current/voltage linear response (admittance), not a fitted equivalent-circuit resistance or a bare high-frequency impedance readout. Knowing β_i, n distinct biases determine the coefficients C_i of this exponential sum, since exponential Vandermonde matrices at distinct real biases are nonsingular by the same zero-count. Divide by the already determined c A_i to get v_i^*=(β_prev(i)−β_i)/c. The vector β+c v^* is a permutation of β so has its Euclidean norm. Since v^*≠0 for distinct slopes on a cycle with n≥2,

    c = −2 (β·v^*)/(v^*·v^*).

It is positive for realizable data. Each β_i+c v_i^* must be one of the known unique β labels; assigning it to its edge gives the predecessor of i. The permutation must be a single cycle. These membership, gain and single-cycle checks are functional checks on the assumed model, not an assertion that alternative external mechanisms have been excluded.

If c were independently known, the coefficient calculated for each possible order is an exponential polynomial. Any two distinct orders agree at at most n−1 biases, so one deliberately chosen generic bias is sufficient to identify the order. In the unknown-gain case, distinct cycles do not even give proportional **whole** C_1 curves after the DC calibration: proportionality would give the same v^* up to positive scale, and the norm constraint enforces identical predecessors.

## Negative control and scope

When all β_i are equal, rate functions have a common scalar factor. The stationary fractions are then independent of u, remain constant under arbitrary time-dependent potential when initialized at steady state, and the measured current scales with that common factor. Even the full small-signal response cannot separate individual rates with the same total waiting time. The distinct-slope hypothesis is substantive, not a device merely to state a general theorem.

This result does not distinguish chemical identities within states, locate a rate-limiting experimental step, justify taking actual frequency to infinity, or settle reversibility. The gain inference uses known equal charge per transition and site conservation; changing either may restore ambiguity. Run python3 check.py and compare replay.txt. It verifies exact rational synthetic inverse-current, two distinct cyclic orders and gain recovery at an integer-exponent control, not an electrochemical measurement.
