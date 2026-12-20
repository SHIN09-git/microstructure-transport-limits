# Joint modulus and residual-stress recovery with sharp normalized-noise order

Author self-check. Same linear graded beam and ideal progressive removal as in the [bending calibration theorem](../graded-removal-bending-calibration/README.md). Effective axial modulus E and initial self-equilibrated axial stress σ are scalar depth functions; no-plane-restraint tensor corrections, irreversible changes by cutting, or experimental assurance are included. [Layer-removal experiments](https://doi.org/10.1016/j.ijmecsci.2006.07.002) illustrate depth differentiation and actual uncertainty; our result concerns a normalized ideal observation protocol, not their instrument errors.

Let w(t)=D(t)/t³ be the normalized pure-moment rigidity, and p(t)=t b(t) be the scaled free-release curvature, t∈(0,1]. Both are measured in sup norm up to error ε. On a fixed class of uniformly C^α E,σ, 0<α≤1, with common positive bounds on E and self-balanced initial resultants, **joint sup-norm recovery of E and σ has optimal order ε^(α/(1+α))**. No separate free axial strain readout is required. This is a conditional uniform inverse modulus and a compatible-profile estimate, not an unregularized numerical differentiation recommendation.

## Stress reconstruction without a singular noise cost

Set v=log t≤0, a=A/t, u=(tA−B)/t², d=D′/t² and q=S_0/A. Logarithmic derivatives below have subscript v. The preceding theorem gives uniform E,a,u,d discrepancies O(ε^(α/(1+α))) from the w discrepancy, using d=w_v+3w. The equilibrium identity q′(t)=−(D b)′(t)/(tA−B), q(1)=0, can be integrated by parts in log thickness:

    q(v)=−(w p/u)(v)+∫_v^0 (w a/u²)(z) p(z) dz,
    σ/E=q+(a/E) q_v,
    q_v=−[(d−w)p+w p_v]/u.

Here p(1)=0 as b is the free-release curvature change relative to the initial balanced specimen. To check the integral identity, differentiate D b=t² w p, use u_v=a−2u and subtract the derivative of w p/u; the leftover coefficient is exactly w a/u².

The data p themselves decay as O(t^α) at the depth endpoint: put m_*=(B/A)/t, and write p=−∫_0^1 (z−m_*) E(tz)[(σ/E)(tz)−(σ/E)(0)] dz / w. All weights remain bounded and w is uniformly positive, so the decay follows. Moreover p_v is uniformly C^α on the log half-line. Indeed p=−(s_1−m_*s_0)/w with s_0=S_0/t, s_1=S_1/t², and the log derivatives s_{0,v}=σ(t)−s_0, s_{1,v}=σ(t)−2s_1 are C^α by the bounded constitutive priors. The normalized modulus moments, their log derivatives, m_* and w have the same uniform regularity by the preceding identities. Therefore the usual backward difference estimate yields ||Δp_v||∞≤C ε^(α/(1+α)).

The integral in q has a uniform Lipschitz-equivalent error from the coefficient errors times ∫|p| (finite by exponential decay in log thickness). The raw difference contribution satisfies

    ∫_(−∞)^0 |p_1−p_2| dv ≤ ∫_(−∞)^0 min(ε,C exp(αv)) dv
                          ≤ C ε(1+|log ε|).

That is smaller than ε^(α/(1+α)). The remaining factors in the two displayed reconstruction identities have uniformly positive denominators, completing the joint upper rate. In particular a crude ε times the full infinite log-length would be incorrect; the small-thickness forward decay is essential.

## Matching lower bound with the modulus held fixed

Keep E=1 for both profiles (so w=1/12 exactly). Perturb the zero residual stress by a compact interior bump of width l and height η l^α with exactly zero zeroth and first stress moments; for example use a fixed rescaled second derivative of a smooth supported bump. Initial force and moment balance are exact. Outside the support thickness window, both scaled curvatures are identical: the incomplete prefix has not yet encountered the bump, or the whole zero two-moment bump has been retained. Inside the window, each cumulative stress moment changes by O(l^(α+1)) and t remains bounded below, so the sup difference in p is O(l^(α+1)); yet the stress differs by c l^α. A common midpoint observation proves the matching uniform lower bound on stress alone, even with the full normalized bending curve known. The broader class’s modulus lower bound was shown separately.

A test can in principle apply a couple proportional to t³ to observe 1/w up to a constant; comparing scaled curvature p rather than raw very-thin curvature is part of the assumed protocol. Real removal damage, the smallest measurable t, and stability when depths are uncertain are not included in this theorem. Run `python3 check.py | cmp - replay.txt` for exact moment and normalization checks.
