# Temperature tomography of rates with unknown Arrhenius prefactors

Research note, author self-check only. In the exact scalar parallel-laminate model of [the endpoint-invariant notes](../viscoelastic-activation-spectrum-invariants/README.md), full curves modulo horizontal shifts can recover joint activation energies and log-prefactors, even if the Arrhenius branches cross. This is an accuracy-free identification theorem and not a laboratory sampling or noise result.

The exact rational response at reciprocal temperature beta is

    H_beta(s) = C0 + M sum_j wj s/(s+exp(Pj-beta Ej)),   Pj=log pj.

Weights are positive and sum to 1. C0 and M are constant. At a fixed beta equal rates may be combined; the distinct negative poles and their residues identify rates and combined weights from the rational curve, since each residue is strictly negative and cannot cancel. A horizontal shift multiplies all recovered rates by the same factor (the inverse factor depending on convention) and does not change any weights. Center the log rates by their weighted mean: the centered one-dimensional law is exactly the projection x-beta y of the centered weighted law of (P,E). The missing common shifts in P and E are unavoidable because they act by separate horizontal shifts at each temperature.

## A finite number of complete curves

Suppose each candidate has at most n joint support points, weights arbitrary and unknown. At 2n distinct temperatures, equality of complete curves modulo independent horizontal shifts implies equality of centered joint laws. For a proof, subtract the two centered weighted laws. Its projection moments of order k vanish at each specified beta, and are polynomials of degree ≤k in beta. Thus for k=0,...,2n-1 they vanish identically. Choose one beta outside the finitely many slopes that collapse different joint points in the union. The corresponding projected signed measure is supported on at most 2n distinct numbers; its first 2n moments vanish. Polynomial interpolation isolates each atom so the signed measure is zero. This is only a sufficient count, not claimed optimal. More generally, on an interval of temperatures the same argument handles bounded support by extracting every mixed moment and using polynomial approximation on the compact support of both candidates.

For the special case of n known equally weighted mechanisms, with possible repeated points, n+1 temperatures suffice. Their first n projected power sums then agree for every beta by the same polynomial argument. Newton identities give equality of the degree n monic polynomials whose roots are the n projected coordinates counting multiplicity, for every beta. Choose one generic beta separating the union to get equality of the joint multisets. Coincidences at measured temperatures do not harm either proof. Complete curves are not individual instrument readings.

## A constructive lower obstruction for specified temperatures

For any m≥2 specified distinct positive temperatures beta_i, take u_i=t_i(beta_i,1) with t_i>0 and superincreasing t_i. In the log-prefactor/activation plane construct two weighted joint configurations of 2^(m-1) points each: all even versus all odd subset sums of the u_i. Toggling membership of i exchanges parity yet leaves the beta_i projection unchanged because u_i lies in its kernel. Thus the two complete unshifted response curves agree at each of those m temperatures. Distinct subset sums follow from the second coordinate and superincrease. Both joint laws have the same barycenter (each index occurs with probability 1/2 in each parity class since m≥2), so they remain distinct after centering: they are not related by a joint shift. Add a common positive activation offset if desired. At any generic other beta their projected laws differ, including after log centering, so they truly disagree outside the specified sampling design. This proves at least floor(log2 n)+2 temperatures may be needed in the worst case when n≥2, by taking m=floor(log2 n)+1 and n as an upper bound; for exact known n with equal weights, pad both configurations with identical common components if necessary.

This deliberately leaves a gap between worst-case obstruction and sufficient counts, and offers no claims about near coalescence, reconstruction stability, optimal design, arbitrary tensor microstructure, or actual viscoelastic instrument bandwidth.

Run: `python3 check.py | cmp - replay.txt`. Exact finite rational projection check only.
