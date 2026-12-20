# A positive thickness cutoff hides modulus even in the measured part of a graded section

Author self-check. The full zero-endpoint [bending recovery theorem](../graded-removal-bending-calibration/README.md) assumes a calibrated pure-moment rigidity curve for every retained thickness t>0. Actual layer removal stops at positive thickness. In the same ideal linear graded beam, **knowing the complete exact rigidity trace on [t_0,1] does not in general fix the modulus even on (t_0,1]** if no absolute extensional/first-moment stiffness is independently supplied. The example below uses t_0=1/2 and zero original residual stress in both specimens, so adding the entire free curvature or free-strain trace gives no information. Not a finite plate, destructive procedure, or physical specimen experiment; experimental measurement context in [layer-removal uncertainty](https://doi.org/10.1016/j.ijmecsci.2006.07.002).

## Construction at a fixed positive cutoff

Use the normalized variables of the full theorem (log thickness v=log t, a=A/t, u=(tA−B)/t²). Fix target rigidity D(t)=t³/12 for t≥t_0, so d(t)=D′/t²=1/4. The normalized ODE is

    u_v=a−2u,    a_v=(1/4)(a/u)^2−a.

The constant-modulus reference E_1=1 has (u,a)=(1/2,1). For the alternative start at t_0 from (u_0,a_0)=(1/2+λ,1+λ), λ=10^(−4). Then B(t_0)=t_0²/2 still equals the reference, but A differs. Define E_2(t)=(a/u)^2/4 above t_0 using this ODE. It is positive and differs from 1 already at t_0 (and hence just above by continuity). The prior Lyapunov matrix Q gives quantitative existence for all v≥log t_0: on the box of coordinate distance ≤1/1000 about (1/2,1), the Jacobian differs from J_0 only in its second row, by total absolute difference <1/20 as verified rationally. With ||Q||≤13/2, the symmetric Lyapunov derivative stays negative there. The initial Q energy is 2λ² and Q≥(1/2)I, so the state never leaves the box and the solution exists on the entire required interval.

It remains to realize the initial moments by a positive continuous prefix, not merely assign abstract ODE initial conditions. In y=z/t_0∈[0,1] take a cubic polynomial E_pref(y) satisfying

    ∫ E_pref = 1+λ,   ∫ y E_pref = 1/2,
    ∫ y² E_pref = 1/12 + 1/[4(1+λ)],
    E_pref(1)=(a_0/u_0)^2/4.

The mapping from cubics to these four constraints is invertible: a polynomial with the first three moments zero is a multiple of the shifted degree-three Legendre polynomial, which is nonzero at the endpoint. The rational solution in the checker has the sum of absolute nonconstant-perturbation coefficients (including the constant correction from 1) below 1/20; thus the prefix is positive. Its final value agrees with the above-threshold value and its moments give both the normalized starting state and target D(t_0). Integrating A,B,C above t_0 gives exactly the ODE A,U, since A′=E_2 and U′=A; D′=E_2 (U/A)^2=t²/4 and D(t_0)=t_0³/12. The entire observed rigidity curve therefore matches the constant specimen, with different E on a part of the observed depth range. E_2 is continuous and Lipschitz (one-sided derivative slopes at t_0 are allowed).

## What extra endpoint calibration does

If **both** A and B at any one observed positive t are independently known (equivalently A and the neutral axis there), the normalized ODE has a known nonsingular initial/terminal state, and exact D then uniquely fixes E over the connected observed thickness interval. They do not fix the unobserved prefix: any continuous sufficiently small modification there with all three relevant moments zero and vanishing near the cutoff preserves that data. An original full-section rigidity D(1) alone, or even the whole truncated bending trace, is not equivalent to A and B. These facts explain why the exact continuum proof at t=0 must not be treated as a finite-thickness experimental guarantee.

Run `python3 check.py | cmp - replay.txt` for exact cubic constraints, positivity and Lyapunov-box bounds. The normalized ODE argument proves the continuum match; no numerical matching or arbitrary effective thickness is used.
