# A heat sink and perfect insulation have different sharp harmonic ordering limits

Author-checked resistance-coordinate theorem, not app validation. It generalizes [the prescribed-temperature far-face threshold](https://github.com/SHIN09-git/microstructure-transport-limits/blob/b400127440d5e973196aa8f1a27085899b974499/thermal-order-harmonic-sharp/README.md); use [Gesztesy–Kirsten](https://arxiv.org/abs/1712.00928) for one-dimensional determinant background. A calibrated Robin condition is part of the model. In particular one may not substitute an arbitrarily weak sink for perfect insulation in a universal ordering guarantee.

Let 0≤w≤W on [0,T], W>0, and solve -u''+iω w u=0 with u(0)=1 and u'(T)+κu(T)=0. Here κ≥0 is fixed and real (zero is exactly insulated). As before use Q=Im[-u'(0)]/ω and compare equal-mass profiles by F(y)=∫_0^y(w_1−w_2)≥0. Put b=κT, q=ωWT² and z=(1+i)√(q/2).

* For **b>0**, monotonicity Q(w_1)≥Q(w_2) holds for every such pair exactly when q≤q_*(b), defined by the first continuous-phase equality
      arg_cont [cosh(z)+b sinh(z)/z]=π/4.
  The cutoff increases strictly with b; its limit as b→∞ is π²/2. As b↓0 it tends to 2a_0², where tanh(a_0) tan(a_0)=1 and 0<a_0<π/2.
* For **b=0** the exact cutoff is **π²/2**, not the limit above.

In each case above the stated cutoff there are reversed same-histogram pairs; below and at it, the comparison is strict for distinct ordered profiles. The theorem concerns only the stated heat-flux quadrature. Amplitude and phase separately need not be ordered.

## Known nonzero Robin sink

Take the right-hand solution v(T)=1,v'(T)=-κ. At each y the functions v(y)/(1+κ(T−y)) and -v'(y)/κ are relative determinants of I+iωK for the free Dirichlet–Robin and Neumann–Robin suffix operators respectively, where K=A^(-1/2) w A^(-1/2). This follows by the same logarithmic Wronskian derivative / Green trace identity as in the prescribed-temperature proof, with both right boundary values for v fixed as the parameter varies. Both free operators are positive for κ>0. Their continuous phases Φ_D(y),Φ_N(y) are sums of atan(ω μ_j), μ_j the eigenvalues of K. Zero extension to the full interval, codimension-one interlace and constant W comparison give

    −2Φ_D^W(0) ≤ arg_cont(−u u') =
    Φ_D(y)+Φ_N(y)−2Φ_D(0) ≤ atan(ω μ_1^N(y)) < π/2 .

This establishes the sign precisely through the first crossing above. At the endpoint the lower margin is positive for interior y unless the full phase equals its constant-W bound and both suffix phases vanish; in the latter case w would have to be constant W, which has positive suffix phases. Strict phase comparison when w<W on positive measure follows also by the trace derivative against its nonzero positive deficiency. For any larger q choose a constant background w_0<W whose scale is slightly above the cutoff. As y approaches T the suffix phases vanish, hence Re(-u u') is negative on an interior interval near T. Perturb by opposite exchanges in two adjacent equal boxes in that interval, yielding same-histogram reversed profiles exactly as in the Dirichlet argument.

The homogeneous determinant phase is strictly increasing in q (positive spectral sum). At any q relevant to the first crossings its angle decreases as b increases: the cosh term has strictly larger continuous phase than sinh(z)/z, since their ratio z coth(z) is the positive-real, positive-imaginary unit Dirichlet thermal admittance; this last sign also follows from its coercive energy identity. Combining the two terms with positive coefficients interpolates their angles without phase wrapping. Their individual first π/4 points are 2a_0² and π²/2 respectively. This proves the strict behavior and both limiting values of q_*(b).

For completeness, the finite κ sink also changes the sharp far-end order-certificate exponent. Below threshold, |v(y)|≥1+κ(T−y), |-v'(y)|≥κ by determinant moduli, the denominator |v(0)| is bounded, and both angle margins are uniform. The quadrature derivative hence controls the ordinary cumulative deficit with positive constant independently of far-end standoff, giving a sharp **quadratic** L¹ deficit. At threshold the lower margin is bounded below by c(T−y): the full Dirichlet–Robin phase deficit from W bounds a multiple of ∫(W−w)t[1+κ(T−t)]/(1+κT)dt, the free DR Green diagonal; the suffix NR phase bounds a multiple of ∫_y^T w(t)[1/κ+T−t]dt, the free NR diagonal. On the final half those terms combine to give the bound, and use that half for earlier y. These comparisons use the same inverse-real-part trace bound from the Dirichlet case. Thus the terminal quadrature kernel is bounded below by c(T−y), giving the **cubic** universal L¹ exponent by layer cake. Swapping two small adjacent boxes at the end of a binary profile sharpens the test: along the interpolation the deficiency from W is confined to O(ε) near T, so its phase deficit and suffix phases there are O(ε). The kernel is O(ε), and the cumulative perturbation integrates to O(ε²), yielding the sharp O(ε³) bound. With positive far-end standoff the critical bound is quadratic. These exponents are uniform over allowed bounded histograms, not claimed exact for every individual profile.

## Perfect insulation is singular

For κ=0, set v(T)=1,v'(T)=0. Its first factor v(y) is the Dirichlet–Neumann determinant, phase Φ_DN(y). For suffix of nonzero mass m=∫_y^T w, its second factor is

    -v'(y) = iω m det(I+iω K_c),

where K_c is the compression of K_DN=√w A_DN^(-1)√w to the subspace perpendicular to √w on that suffix. To verify this identity, first use positive κ: the free NR kernel is 1/κ+T−max(t,s), so its weighted matrix is the ND weighted Green operator plus κ^-1 |√w><√w|. Multiply the relative determinant by κ and pass to κ=0. The rank-one determinant expansion, or Schur complement on span √w, gives iω m times the determinant of the compressed ND operator. The free ND and DN kernels differ by T+y−t−s; after weighting their difference vanishes on the compression, so the compressed operator is exactly K_c. If the suffix has zero mass, v'=0 and the local quadrature derivative is zero there, consistent with the formula.

Its phase Φ_c is nonnegative and strictly less than Φ_DN(y) for nonzero suffix, by compression eigenvalue comparison and strict trace loss: the diagonal form of K_DN on √w is positive. The phase now reads π/2+Φ_DN(y)+Φ_c(y)−2Φ_DN(0), giving upper bound strictly below π/2 where the suffix has mass and lower bound π/2−2Φ_DN^W(0). The latter is at least −π/2 precisely through the first π/2 crossing of the phase of cosh(z), which is q=π²/2. At that endpoint the nonzero suffix contribution keeps the corresponding interior comparison strict. Above the cutoff take a constant w_0<W whose phase is just past π/2; the phase as y→T tends to π/2−2Φ_DN(0)<−π/2 and gives the reversal as before. No optimal quantitative stability exponent is asserted for exactly insulated conditions.

The final ordering implication in both boundary cases is the Wronskian derivative of input admittance along coefficient interpolation: dQ/dλ=∫(w_1−w_2)Re u²=2∫F Re(-u u'). At κ=0, whenever F(y)>0 the right-side total masses differ, so the interpolating suffix has positive mass for interior interpolation parameters. Thus zero derivative on an empty suffix does not invalidate strictness. All claims use bounded real nonnegative profiles; no heat exchange or extra storages at the boundary other than the stated Robin term are inferred.

Replay checks the constant-profile phase crossings and the compressed Green identity algebra: python3 check.py | cmp - replay.txt.
