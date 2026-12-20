# Sharp harmonic cutoff for thermal ordering: ω W T² = π²/2

Author-checked ideal resistance-coordinate result; not instrument validation. Standard harmonic multilayer transfer is treated by [Cahill](https://www.conoptics.com/wp-content/uploads/2013/09/Analysis-of-heat-flow-in-layered-structures-for-time-domain.pdf), and [Gesztesy–Kirsten](https://arxiv.org/abs/1712.00928) develop the general one-dimensional determinant machinery. We use a simple relative determinant on two terminal segments; the threshold comes from its spectral phase and is not a generic thermal skin-depth assumption. Compare the unconditional **positive-real-Laplace** ordering theorem [here](https://github.com/SHIN09-git/microstructure-transport-limits/blob/ab057126ddd286163346a3996af7142337b0bb71/thermal-order-one-read/README.md).

## Exact universal threshold

Let 0≤w≤W on [0,T] with W>0, and fix ω>0. Solve -u''+iω w u=0 with u(0)=1,u(T)=0, adopting the e^(iωt) convention. Set D=-u'(0) and Q=Im(D)/ω. Suppose w_1,w_2 have the same total weight and F(y)=∫_0^y(w_1−w_2)≥0. Then Q(w_1)≥Q(w_2) for all such pairs **if and only if**

    q = ω W T² ≤ π²/2.

At and below the threshold the inequality is strict unless the two profiles agree almost everywhere. Above it, there are counterexamples with **identical histograms**. For q below threshold the one-sided ordering deficit has sharp cubic scaling in L¹ distance to the descending rearrangement if changes can touch the opposite clamp, and sharp quadratic scaling with fixed positive resistance standoff. At threshold the general sharp exponent is five, and with fixed standoff it is still quadratic. Sharpness is uniform over bounded histograms, not a statement about every fixed profile. The measured signal is the normalized imaginary admittance with prescribed opposite Dirichlet condition, not magnitude or phase alone.

## Spectral proof of the sign

Let v be the right solution v(T)=0,v'(T)=-1, so u=v/v(0). For each y<T, let A_D and A_N denote -d² on [y,T] with Dirichlet-right and respectively Dirichlet-left or Neumann-left boundary. Put K_B=A_B^(-1/2)w A_B^(-1/2), a positive trace-class operator. The normalized functions v(y)/(T−y), -v'(y) are det(I+iω K_D), det(I+iω K_N), respectively. One direct proof: for general scalar z, take the left homogeneous fundamental solution normalized by Dirichlet data (0,1) or Neumann data (1,0), and the right v. The Wronskian is v(y) or -v'(y). Differentiating in z and integrating the Lagrange identity gives its logarithmic derivative ∫w(x)G_z(x,x)dx, with Green kernel the product of left/right solutions divided by their Wronskian. This is Tr[K_B(I+zK_B)^(-1)]. Normalize at z=0 and extend by analyticity. Trace class follows from bounded w and summable free inverse eigenvalues. This proof does not choose independent phase branches for the factors.

Define their continuous phases Φ_D(y),Φ_N(y) by the sums of atan(ω μ_j(B)), where μ_j(B) are the decreasing eigenvalues of K_B. They are nonnegative and absolutely summable. The unwrapped phase of -u u' is

    Θ(y)=Φ_D(y)+Φ_N(y)−2Φ_D(0).

Restricting the left Dirichlet domain by moving y inward decreases all μ_j(D), by the variational principle and zero extension. The DD space has codimension one in the ND space, so ND/DD inverse eigenvalues interlace, μ_j(N)≥μ_j(D)≥μ_(j+1)(N). The corresponding phase difference is between zero and atan(ω μ_1(N)), by telescoping. Since μ_1(N)≤4WT²/π², this gives Θ(y)≤atan(4q/π²)<π/2. At the other end Θ(y)≥−2Φ_D(0)≥−2Φ_D^W(0), where constant W dominates via the variational principle. For this constant profile,

    Φ_D^W(0)=arg_continuous( sinh(√(iq))/√(iq) ).

It increases strictly with q by the positive eigenvalue sum. At q=π²/2, √(iq)=(1+i)π/2; the hyperbolic sine is positive pure imaginary, divided by a factor with angle π/4. The unwrapped phase is π/4: along the path from q=0 to that point the numerator has nonnegative real and positive imaginary parts, with no extra winding. Consequently Re(-u u')≥0 in the entire admissible band. Below threshold its size is bounded above and below by positive constants times (T−y)/T², using the two uniform angle margins and the determinant modulus bounds (each factor has modulus at least one, and the products have uniform upper bounds by their trace bounds).

For any equal-mass perturbation, the Wronskian of two left-normalized solutions gives the derivative of D as iω∫δw u². Integrate along the segment w_2→w_1 and by parts: the Q derivative is 2∫ F Re(-u u'). Hence the comparison. If q>π²/2, take a constant background w_0<W whose dimensionless scale is just above threshold. For y sufficiently close to the far end, the two suffix phases are small, while -2Φ_D(0) is strictly, slightly below −π/2. The kernel is negative on an interior interval there. Take two consecutive short equal-length boxes in that interval and perturb the base by +ε in the left box and −ε in the right for specimen 1, with the opposite perturbation for specimen 2. The pair has identical histograms, the chosen ordering has F≥0, and the derivative at ε=0 is strictly negative. Small ε retains [0,W] and reverses the comparison. This establishes the exact universal cutoff, rather than only exhibiting a very high frequency counterexample.

## What changes exactly at the cutoff

At q=π²/2, write the margin to the decreasing-side phase boundary as

    Θ(y)+π/2 = Φ_D(y)+Φ_N(y)+2[Φ_D^W(0)−Φ_D(0)] .

A quantitative lower margin follows from positive operator comparisons. The derivative of Φ_D along the coefficient interpolation from w to W equals ω Tr[(I+ω² K_D²)^(-1) A_D^(-1/2)(W−w)A_D^(-1/2)] on the full interval. Thus the phase deficit is between constant multiples of ω∫_0^T (W−w(t))t(T−t)/T dt, the free DD Green diagonal. The ND suffix phase is at least a positive constant times ω∫_y^T w(t)(T−t)dt, because atan(ωμ) is comparable to ωμ on this bounded range and the free ND Green diagonal is T−t. Combine these on the final half of the interval: there t/T≥1/2, and the contributions of w and W−w add. This yields Θ(y)+π/2≥c (T−y)²/T² for every y. The other phase margin stays positive by the upper interlace bound. Determinant modulus estimates now show

    Re(-u u') ≥ c (T−y)^3/T^4 .

This is positive for y<T. Combined with the variational derivative it bounds a cumulative ordering deficit by a positive multiple of ∫(T−y)^3F(y)dy. For comparison to descending rearrangement with fixed histogram this equals the integral of w_down−w against (T−y)^4/4. By layer cake, the least exchanged loss for equal portions of length δ_t at a superlevel boundary b is when the portions are directly adjacent to b; at distance l=T−b the loss is l³δ_t²+(l/2)δ_t⁴≥(3/2)δ_t^5, since l≥δ_t. Integrating levels bounds the deficit below by a positive multiple of ||w−w_down||_1^5 (constants may depend on the histogram oscillation). If the rearranged interval stays a fixed distance from the far face, use lower bound (T−y)^3≥a³ instead, obtaining the quadratic exponent. The analogous below-band layer-cake argument with weight (T−y) yields cubic or quadratic, as in the one-face positive-real theorem.

For sharpness at threshold take a decreasing binary profile equal to W except for a lower-valued last interval of length ε, and exchange it with the preceding interval of length ε. Throughout the interpolation all departures from W lie within the last 2ε. The upper phase-deficit estimate above, and the trace bound for both suffix phases there, give Θ+π/2=O(ε²) throughout the support of F. The kernel is then O(ε³), while the cumulative F has area O(ε²). Thus the admittance gap is O(ε^5) with L¹ mismatch of order ε, matching the lower exponent. Below threshold the same argument without the vanishing phase margin gives O(ε³). Away from the clamp exchange around a fixed interior binary jump to obtain the quadratic example. These sharpness examples concern the uniform class of bounded histograms, not every single histogram. The stated constants rely on known W,T and on the fixed far-side boundary condition; no device frequency or tissue/model extrapolation is inferred.

Replay checks the constant-coefficient phase crossing and the fifth-power layer-cake algebra, not experimental data: python3 check.py | cmp - replay.txt.
