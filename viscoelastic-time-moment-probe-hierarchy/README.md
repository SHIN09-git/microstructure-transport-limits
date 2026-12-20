# Optimal finite-query recovery hierarchy for time moments of relaxation

Author self-check; passive scalar rheology under bounded complex readout error, not instrument calibration, clinical use, or experimental validation. Extends the [viscosity case](../viscoelastic-viscosity-complex-probe-limit/README.md). The primary modeling obstacle is the ill-posed identification of generalized Maxwell rates from DMA discussed by [Jalocha–Constantinescu–Neviere](https://doi.org/10.1016/j.ijsolstr.2015.04.018); this statement targets integrated time-domain observables rather than fitting a particular spectrum.

For probability laws μ on known 0<a<b, supported in [a,b], write T(s)=∫s/(s+r)dμ and G(t)=∫exp(-rt)dμ. The k-th inverse-rate moment is

    M_k=∫r^(-k)dμ = 1/(k−1)! ∫_0^infinity t^(k−1) G(t) dt.

The normalized plateaux are known. A complex observation at any ω>0 is T(iω) with absolute deterministic error ≤ε. For deterministic methods using at most n observations, even adaptively, put p=floor((k−1)/2).

- If p<n, the sharp worst-case error exponent is **2(n−p)/(2(n−p)+k)**.
- If p≥n (equivalently k≥2n+1), the worst-case error stays bounded away from zero even with exact complex readings and freely chosen positive frequencies.

Thus M_1, viscosity, has exponent 2n/(2n+1); M_2 has n/(n+1); later time moments are systematically less observable. These are powers as ε→0 at fixed n,k and fixed nondegenerate rate window. Frequencies may shrink if no device floor is imposed. The theorem does not identify the full spectrum, allow temperature-dependent plateaux, or assert rates for private randomization or repeated independent device noise.

## Upper

If k=2p+1, write loss divided by ω as ∫r/(r²+y)dμ with y=ω²; its Taylor coefficient of y^p at zero is (-1)^p M_k. If k=2p+2 instead use storage divided by y as ∫1/(r²+y)dμ (baseline already subtracted), and again its coefficient is (-1)^p M_k. Evaluate at n nodes y_j=c_j² h² with fixed positive distinct c_j. Extract the y^p coefficient from degree-(n−1) interpolation. Node ratios are fixed, so the weights are O(h^(-2p)); Taylor remainders at the nodes are O(h^(2n)) uniformly over the compact rate window. Dividing the raw observations by ω or y gives total error O(ε h^(-k)) after interpolation. Balance that term with O(h^(2(n−p))) to obtain the exponent. A trivial constant estimate supplies the upper bound for k≥2n+1.

## Lower by a noisy/exact dichotomy

Run the procedure on the exact transcript of a fixed uniform probability μ0 on N=2n+k+2 distinct interior rates r_i. All signed perturbations below are real rational Stieltjes transforms R(s) with fixed denominator D(s)=product_i(s+r_i), bounded coefficients in the numerator and numerator degree ≤2n+k−1. Thus partial-fraction signed masses at the r_i are uniformly bounded and sum to zero (R decays faster than 1/s). Choose uniform small multiplicative constants so μ0± half the signed perturbation remains positive and normalized. On each queried frequency the difference from μ0 is ±s R(s)/2, while the magnitude of the M_k gap is the absolute coefficient of s^(k−1) in R(s). Signs of the even Taylor coefficients of 1/D are positive, and all its odd coefficients are negative, since each factor (s+r_i)^(-1) has alternating Taylor coefficients.

For p<n choose h∈(0,1] and set d=2(n−p). Label recorded frequencies high if ω≥h. The number queried can be padded with dummy frequencies after termination so the list has n entries.

**Case 1: at most n−p high frequencies.** Let P_H(s)=product_high (s²+ω_j²)/(1+ω_j²), so P_H(0)≥2^(-n)h^d and |P_H(iω)|≤P_H(0) when ω≤h. Set

    R(s) = c h^d s^(k−1) P_H(s)/(P_H(0) D(s)).

The coefficient of s^(k−1) is c h^d/D(0), numerator coefficients are uniformly bounded, and the transfer differences vanish at high observations and are O(h^(d+k)) at the low ones.

**Case 2: more than n−p high frequencies.** Let P be the same product over all recorded frequencies. In computing the coefficients of P(s) in s², choose n−p high factors and freeze them at their constant terms. Their product is at least 2^(-n)h^d; the remaining p factors have coefficient sum one. Positivity therefore shows that the sum of the first p+1 coefficients of P is at least that bound. Choose j≤p with coefficient of s^(2j) at least a constant times h^d. Set R(s)=c s^(k−1−2j) P(s)/D(s). Its numerator power is nonnegative, and all contributions to s^(k−1) involve even coefficients from 1/D, so the target magnitude is bounded below by c times the selected coefficient divided by D(0). Every observation is matched exactly. For both cases choose h as a small constant times ε^(1/(d+k)), allowing the reference transcript in both worlds and making their target gap Ω(h^d). This construction is valid for deterministic adaptive selections because the full reference transcript, and thus every decision prefix, is realizable in both worlds.

**Case p≥n.** Use the product over all recorded frequencies; its n+1 coefficients in s² sum to one. Some j≤n≤p has coefficient at least 1/(n+1). The second construction then yields a fixed positive M_k gap with exact equality at all n queried complex points, irrespective of where those frequencies were placed.

Run `python3 check.py | cmp - replay.txt`. The checker verifies exact complex aliases in the exact branch, series/measurement dimensions, and exact coefficients for synthetic low-dominated cases.
