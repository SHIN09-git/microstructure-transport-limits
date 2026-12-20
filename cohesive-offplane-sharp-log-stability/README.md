# Sharp logarithmic recovery of a cohesive law from off-plane displacement

Author self-check. This is a periodic **antiplane elastic strip** with a scalar cohesive interface, not a general moving mode-I crack, nonlinear damage history, or PMMA experiment. [Hong and Kim's field projection paper](https://www.sciencedirect.com/science/article/pii/S0022509603000231) discusses far-field law inversion and ambiguity; [Oh and Kim](https://www.sciencedirect.com/science/article/pii/S0013794412004389) apply a hybrid inverse method to mode-I PMMA; [this size-effect paper](https://doi.org/10.1061/%28ASCE%29EM.1943-7889.0000254) provides numerical examples of substantially different laws with close load curves. Our result is the sharp uniform inverse order in one specified stable geometry, with the same drive, known jump and traction endpoints, and positive decreasing laws on the sampled branch.

In 0<y<L, horizontal period 2π, let U be the harmonic antiplane displacement with known top U(x,L)=g(x), and reflect oddly below the interface. Set b=U(x,0), jump D=2b and traction t=G U_y(0,x)=T(2b). Assume the cohesive law has a global M-Lipschitz extension with 2M<G/L (it may have an ascending branch before the visited interval). The observation U(x,h), 0<h<L, is known up to deterministic sup-norm error over the full horizontal line. The sharp worst-case modulus for recovering T on a common visited jump interval is order 1/log(1/noise). The lower statement holds even if measurements cover all heights ≥h and both endpoint tractions/openings are agreed.

## Uniform upper bound

Fourier reduction gives L b+T(2b)=F_g, with L_n=G |n| coth(|n|L), L_0=G/L; F_g multiplies g_n by G|n|/sinh(|n|L) and G/L in mode zero. The trace energy is strongly convex under the slope condition. For Lipschitz F_g, Lip(b)≤Lip(F_g)/(G/L−2M) and Lip(t)≤2M Lip(b). For the first bound subtract two translates, obtaining an equation with slope ≥−2M. Test the difference minus a constant barrier by its positive part: for v on the trace, harmonic extension V to the strip with zero upper value gives <L v,v_+>=G∫∇V·∇V_+≥(G/L)||v_+||² by vertical Cauchy–Schwarz. Applying this to both signs proves the Lipschitz estimate.

Two observations that differ by ≤ε give |Δb_n|≤Cε exp(|n|h); the zero mode multiplier is (L−h)/L. Known common g implies Δt_n=−L_n Δb_n. Smooth each difference by the nonnegative normalized Jackson trigonometric polynomial proportional to [sin(Nx/2)/sin(x/2)]⁴, of degree 2N−2. Its first absolute moment is O(1/N): normalization is order N³ and the unnormalized kernel is bounded by min(N⁴,C/|x|⁴). The Lipschitz bias is O(1/N). The remaining traction low-mode error is ≤Cε N² exp(2Nh); bottom error has no larger order. Take N a sufficiently small constant times log(1/ε). For a visited D choose x with 2b_1(x)=D; then |T_1(D)−T_2(D)|≤||Δt||∞+2M||Δb||∞. This does not assume one already knows the point x from the noisy data.

## Exact admissible lower family

Take G=L=1, a=1/10, b_0=2+a cos x and T_0(D)=1/4−(D−4)/8 on [4−2a,4+2a]. Fix g by F_g=L b_0+T_0(2b_0), using only constant and first modes. For even n≥8 set

    c_n=(L_n−L_(n−2))/(L_(n+2)−L_n),
    P_n=cos((n−2)x)−(1+c_n)cos(nx)+c_n cos((n+2)x),
    b_n=b_0+η P_n/n²,  t_n=T_0(2b_0)−η L P_n/n²,   η=1/2000.

These fields solve the same equilibrium with the same g when T_n is the graph t_n versus 2b_n. At x=0,π, both P_n and L P_n vanish by the unweighted and weighted coefficient sums. Thus the bottom range and both endpoint tractions coincide exactly; the means and all modes below n−2 match as well.

The correction u(j)=L_j−j=2j/(exp(2j)−1) is positive decreasing and ≤4j4^(−j). Hence the two adjacent gaps lie in (1,2), and |c_n−1|≤4u(n−2)≤1/n for n≥8. The last step uses the decreasing integer sequence 16n(n−2)4^(−(n−2)), already <1 at 8. Write P_n=−4 sin²(x)cos(nx)+(c_n−1)[cos((n+2)x)−cos(nx)] and use |sin(jx)|≤j sin x over 0≤x≤π. Then |P_n′|≤8n sin x. The two side coefficients of L P_n−L_n P_n have magnitude at most 2 and 2c_n, giving |(L P_n)′|≤15n² sin x and ||L P_n||∞≤6n. Thus b_n decreases and t_n increases strictly on (0,π); the law graph there is positive decreasing with Lipschitz slope <1/4. Even symmetry makes it single-valued on the whole period. Common Lipschitz pre-peak and post-tail continuations exist, with zero traction at zero jump, and preserve the global slope bound. Testing only the stated descending branch does not claim the entire material damage evolution is recovered.

At x=π/2, P_n has amplitude 2(1+c_n) and L P_n=L_n P_n there; hence |T_n(2b_n)−T_0(2b_n)|≥η/n at a common visited jump. The field difference at y≥h uses the multipliers sinh(j(L−y))/sinh(jL)≤exp(−j y), yielding sup norm ≤5η n^(−2) exp(−(n−2)h). Take the common midpoint observation and n even of order log(1/noise). This proves the matching uniform lower logarithmic order. The mechanism is attenuation of high horizontal frequencies; exact equality of endpoints and fixed driving do not remove it.

Run `python3 check.py | cmp - replay.txt` for rational sign/slope margins; the analytic proof covers all large n. The data are a full field at a positive standoff and the priors include true bonding/loading and uniform small slope. Finite pixels, a single force readout, or testing a different mode is a different model.
