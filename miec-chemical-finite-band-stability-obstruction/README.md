# Even a full finite-band chemical channel can be poorly conditioned

Author-checked research note; not peer reviewed. The [exact modal sign recovery](../miec-spatial-electrical-spectral-signs/README.md) uses analytic continuation of a cross spectrum. Here an ideal endpoint chemical channel has order-one overlap with all relevant modes, yet on any *fixed bounded frequency band* it can be super-exponentially insensitive to a polynomially sized profile difference. The electrical impedances match exactly at all frequencies throughout the construction.

### Construction and bounds

Use L=2, A=c=Q_L=Q_R=1 and the even midpoint Robin modes φ_n of −d²/dx², with k_n tan k_n=1 and k_n∈(nπ,nπ+π/2), λ_n=k_n². Normalize each in L². For n≥1, |φ_n(0)| is bounded above and away from zero uniformly, and the midpoint primitive ψ_n(x)=∫₁ˣφ_n obeys

    ||ψ_n||∞ = O(1/n),   |ψ_n(0)|+|ψ_n(2)| = O(1/n²).

These follow from the cosine formula and sin k_n=cos k_n/k_n at the boundary.

For a block of N modes n=N,…,2N−1 choose real a_n with Euclidean norm 1 so that

    Σ a_n φ_n(0) λ_n^{−j−1} = 0,       0≤j≤N−2.

There are N−1 linear constraints and N unknowns. For example, set u_n=1/λ_n, P(u)=∏(u−u_n), choose a_n proportional to 1/[u_n φ_n(0) P′(u_n)], and use the Lagrange leading-coefficient identity Σ u_n^j/P′(u_n)=0 for j≤N−2. Let f_N=ε Σ a_n ψ_n with ε>0 fixed small. Form t_±=m+ψ_low±f_N, where m=2/5 and ψ_low is a fixed weak nonzero midpoint primitive of a separate even mode below the block. Take a_L=t_±(0), a_R=t_±(2), S=1/[t(1−t)] and c=1, as before. Both profiles stay bounded away from 0 and 1 and in a uniform H¹ ball. The shared low term prevents the pair being related by a reflection; the shared mean m≠1/2 prevents a rail exchange.

Flipping all block signs keeps the scalar electrical residues and the baseline unchanged by the preceding variance identity. To see the spatial separation, f_N has weighted mean zero and

    ∫ |f_N|² dx + |f_N(0)|² + |f_N(2)|² 
       = ε² Σ |a_n|²/λ_n ≍ ε²/N²,

again by the zero-frequency variance identity. The two endpoint squares are only O(ε²/N³) by the primitive bounds and Cauchy–Schwarz. Thus the bulk L² difference is at least c ε/N for all sufficiently large N.

The calibrated endpoint chemical cross difference equals 2ε Σ a_n φ_n(0)/(λ_n+s). Expand each fraction to N−2 in s about zero. All these polynomial terms cancel. For |s|≤Ω held fixed and λ_N≥2Ω, the remainder gives

    sup_{|s|≤Ω} |Δ chemical transfer| 
      ≤ C ε sqrt(N) / λ_N × (Ω/λ_N)^{N−1}.

This estimate includes the measured imaginary-frequency band. Since λ_N≍N², the profile error is polynomial while the cross difference decays faster than exp(−cN) for any fixed c. In particular no uniform Hölder-stable inversion exists from that bounded band, even with the known operator, fixed absolute calibration and the additional exact electrical transfer. This is a lower-bound example, not a prescription for optimal sensor locations or stability with an expanding bandwidth.

Replay: python3 check.py | cmp - replay.txt. The arithmetic check exercises the exact cancellation identity on four distinct rational reciprocal rates; the continuous Robin estimates and the weighted norm supply the proof.
