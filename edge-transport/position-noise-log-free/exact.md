# Log-free noisy conductivity queries, with optimal powers in the nondegenerate small-reach range

Research draft; not peer reviewed. Let the two phases on a flat unit torus in dimension d=2 or 3 have scalar conductivities 1 and known \(0<\eta\le1\). The separating interface is \(C^2\) and has known reach at least \(\rho>0\). A raw query gives a sign at one exactly prescribed point. At each read, conditional on the previously disclosed transcript and current coordinate, its chance of equaling the true fixed phase sign is at least \((1+g)/2\), with known \(0<g\le1\). No stationarity, independence, or knowledge of the actual rates is needed. The response kernels do not inspect unrevealed algorithm randomness. Repeated reads are permitted; there is no positional blur or persistent reversal guarantee.

**Theorem.** For fixed \(\rho\), relative error \(\epsilon\) simultaneously in every conductivity direction and probability \(1-\alpha\) are possible with the deterministic worst-case raw-query cap
\[
 C_{d,\rho}g^{-2}\epsilon^{-2(d-1)/(d+3)}
                         (1+\log(1/\alpha)).
\]
The constant is independent of \(\eta>0\). The bound counts ideal phase readings only, not selecting and evaluating reference models or solving elliptic cell problems. At \(\eta=1/2\), fixed confidence, \(0<g\le1/2\), and a fixed sufficiently small nondegenerate reach floor, an independent symmetric channel already requires the same powers of \(g,\epsilon\), for small \(\epsilon\). No matching variable-confidence lower bound or real acquisition assertion is made.

The upper bound differs from reducing each geometric query to a high-confidence majority. That reduction enforces worst-site correctness and pays an extra logarithm. Here a noisy hierarchy is fitted only in a finite \(L^p\) norm, then an unbiased, heavy-tail collar correction compensates the unresolved sites. The new weighted shape remainder is controlled by the **integrated** power of the height error, not by its supremum.

Prior background: the public [curvature protocol](https://github.com/SHIN09-git/microstructure-transport-limits/blob/66374ea2857d076de71fbcd9ff3eb86fd8852815/edge-transport/quadratic-reach-probing.md) supplies coarse reach geometry. The [contrast-uniform weighted gradient and narrow-collar calculation](https://github.com/SHIN09-git/microstructure-transport-limits/blob/66374ea2857d076de71fbcd9ff3eb86fd8852815/edge-transport/contrast-uniform-randomized.md) supplies the PDE estimate used below. The conditional debiasing device is proved here as well, so it does not need a separate publication.

## 1. Coarse geometry and a pointwise tail for cheap noisy heights

Put \(m=d-1\). Read a fixed sufficiently fine reach-dependent grid, using repeated conditional majorities at each center, with total failure at most 1/64. On this event the signed distance reconstructed from mixed voxels has uniform error \(O(q)\), where q is the mesh diameter, by the coarse geometry proof. A homogeneous phase is determined if no mixed voxel is present; the reach floor excludes a missed nonempty component at this mesh size.

For each admissible coarse transcript choose a representative interface consistent with it, smooth that interface in \(C^2\) to obtain a smooth oriented backbone \(\Gamma_0\) and a fixed tubular map \(F_0(y,s)=y+s n_0(y)\). Such a choice is made once per transcript; there are finitely many transcripts at this fixed coarse scale. There is no requirement to fit its grid labels after smoothing. Both the actual interface and any other consistent one lie within \(Cq\) in signed distance of the backbone (use the same mixed-voxel surrogate). For smooth signed distances inside a common smaller reach tube, bounded Hessians and central differences give a common \(O(\sqrt{q/\rho})\) normal difference. Opposite signs on \(s=\pm C'q\) and strict monotonicity of the other signed distance along backbone normals give global single normal graphs, including their orientation and unchanged labels outside that tube. Each graph's \(C^2\) norm is uniformly bounded by the Hessian formula for true signed distance and differentiation of the implicit equation on the fixed smooth backbone. One can obtain the smooth backbone by smoothing any consistent \(C^2\) representative by charts, preserving a smaller tube: local normal invertibility is stable in \(C^2\), and pairs separated by the small chart radius have a uniform positive separation on the compact representative. All constants here are fixed by \(d,\rho\) and the finite collection of the selected backbones. Take q small enough that the heights have a fixed small sup bound and the graphs are \(C^1\)-close. In particular every query along a chart's backbone line in its fixed tube is a comparison with one unknown height.

Use a fixed smooth atlas by boxes with a partition of unity, and approximate each height independently on a nested dyadic rectangular mesh in its box. Fine side lengths are \(l_j=l_0 2^{-j}\) and \(h_j=l_j^2\); write \(h=h_L\) at the last level \(L\). At level j≥1 predict each vertex from multilinear interpolation of the prior vertices. Permit a correction in an interval centered there of half-width \(A h_{j-1}\); intersect the interval with the fixed admissible height range for all vertices. At level 0 use the whole fixed height interval. A fixed number of bisections finds the height to absolute precision \(C_* h_j\) if the interval contains it and all the comparisons are correct. The number is independent of j since \(h_{j-1}=4h_j\); choose it so that \(C_*\) is modest and choose A large enough to absorb \(C_*+C\) from the prior error and the multilinear interpolation error \(C h_{j-1}\) of a true \(C^2\) graph. Even if the actual height is outside, the resulting value remains within the designated correction interval. At each comparison perform \(O(g^{-2}(L-j+1))\) repetitions, with a sufficiently large constant depending on d and the fixed accuracy, so that the probability any comparison is wrong at a given vertex is at most \(c\,2^{-b(L-j)}\) with, say, \(b>16\). The bound holds conditional on earlier information, by the conditional Hoeffding exponential argument. The stipulated channel is only queried along known geometric chart tubes (tests outside the height range are already known).

For any fixed y, its level-L interpolant depends on at most \(C_m\) vertices at each earlier level: all level-j ancestors lie within \(C l_j\) of y, by summing the earlier interpolation radii on the dyadic scale. If there are no inaccurate comparisons at those ancestors through level \(L-k\), all their estimates through that level attain \(C_*h_j\). Thereafter even an arbitrary sequence of wrong comparisons changes the local error by at most \(C\sum_{j>L-k}h_{j-1}\): the interpolation uses nonnegative weights totaling one, its deterministic true-graph error is \(C h_{j-1}\), and corrections are clipped. Consequently the final chart interpolant \(\widetilde v(y)\) obeys
\[
 \Pr\{|\widetilde v(y)-v(y)|>C\,4^k h\}\le C 2^{-bk}
\]
for \(0\le k\le L\), after union over this **local** ancestor set, and the error is bounded a priori by the fixed height range. The same moment bounds hold for the partition-weighted interpolant on \(\Gamma_0\), by convexity. Tail summation gives \(\mathbb E\int_{\Gamma_0}|\widetilde v-v|^4\le C h^4\), without a sup guarantee. The number of raw reads is bounded deterministically by
\[
 C g^{-2}\sum_{j=0}^L 2^{mj}(L-j+1)\le C' g^{-2}h^{-m/2}.
\]

Choose a reference X from a preselected finite h-cover in sup norm of the admissible graph class for this coarse transcript. A finite cover with centers **in the same reach class** exists by equicontinuity and boundedness on the compact backbone: choose first a finite cover of the uniform closure with smaller radius and then one admissible representative from each intersecting ball. Select the closest of these centers to \(\widetilde v\) in \(L^4\). This uses no more raw queries. The true graph has a cover center within h, so for \(w=v_B-v_X\),
\[
 \mathbb E\int_{\Gamma_0}|w|^4\le C h^4 .
\]
Every fit, even a poor one on a bad fine transcript, satisfies the same fixed coarse graph, reach and derivative bounds. All expectations here and below are conditional on a correct coarse transcript or uniformly over their values. The finite-dictionary construction is a free-computation existence algorithm, not a finite-time optimal numerical implementation.

## 2. Integrated shape remainder with a variable-thickness transport

Use \(u=t-v_X(y)\) in a smooth backbone tube with transverse coordinate t. Map X to B by replacing t with
\[
 t+w(y)\,\chi\!\left(u/\sqrt{|w(y)|}\right),
\]
equal to t if w=0, where \(\chi\) is a smooth fixed even cutoff equal to one near 0. Scale its width by a fixed reach-dependent constant if needed to stay inside the small backbone tube. This map is the identity outside \(|u|\le C\sqrt{|w|}\), takes the boundary of X to B, and maps the two phases correspondingly by transverse monotonicity. In ambient coordinates write \(T=I+V\). Where w≠0 differentiation of the formula gives
\[
 |DV|\le C(\sqrt{|w|}+|\nabla_{\Gamma_0}w|)
\]
in the collar. In particular differentiating \(\sqrt{|w|}\) does not cause a singularity: on the support of \(\chi'\) the factor \(w\,u\,\partial_y\sqrt{|w|}/|w|\) is bounded by \(C|\nabla w|\); differentiating the center contributes \(C\sqrt{|w|}\,|\nabla v_X|\). The exact map is Lipschitz across w=0, for example by taking the uniformly Lipschitz regularizations of this width or restricting the formula to line segments and using the continuous zero extension across the zero set. Thus by the fixed small coarse radius and the bounded Hessians, \(\|DV\|_\infty\) is small (use \(\|\nabla w\|_\infty\le C\sqrt{\|w\|_\infty}\)). For a fixed smooth compact backbone (possibly several components), integration by parts gives
\[
 \int_{\Gamma_0}|w|^{1/2}|\nabla w|^2
 =-\tfrac23\int_{\Gamma_0} w|w|^{1/2}\Delta_{\Gamma_0}w
 \le C\int_{\Gamma_0}|w|^{3/2}.
\]
The normal Jacobians are bounded, and direct integration of the collar derivative over t now yields \(\int_{\mathbb T^d}|DV|^2\le C\int_{\Gamma_0}|w|^{3/2}\).

To justify the energy remainder, pull the conductivity of B back by T to X. The pullback coefficient is
\[
 a_X(I+B+R),\qquad B=(\operatorname{div} V)I-DV-DV^\top,\qquad |R|\le C|DV|^2
\]
and is uniformly comparable to \(a_XI\) as a quadratic form independently of \(\eta\). For a fixed affine load, subtract base and perturbed weak cell equations, then test with the potential difference. The weighted energy of the difference is at most \(C\int a_X|DV|^2|\nabla U_X|^2\) by weighted Cauchy–Schwarz and comparability. Testing the perturbed variational problem with the unperturbed minimizer shows that the resulting quadratic correction and the coefficient R both have this energy bound. The contrast-uniform public gradient estimate gives \(\|a_X|\nabla U_X|^2\|_\infty\le C\, e^\top K_Xe\). Thus the relative error after subtracting the first variation is at most \(C\int |w|^{3/2}\).

The integral of the linear coefficient B against the cell field is the usual boundary stress term \(\int_{\Gamma_X}(V\cdot n_X) Q_X\,dS_X\) with \(e^\top Q_Xe=(1-\eta)|\nabla_\tau U_X|^2+(1/\eta-1)|j_n|^2\). For clarity, divergence of \(a_X(|\nabla U|^2 I-2\nabla U\otimes\nabla U)\) vanishes in each phase; integrate by parts and use common tangential gradient and normal flux, so tangential stresses cancel. The boundary trace of V here is \(w(y)n_0(y)\); projecting the graph area back along \(n_0\) gives \( (n_X\cdot n_0)dS_X=J_0(y,v_X(y))\,dS_0\). Hence the known normalized matrix weight is
\[
 A_X(y)=J_0(y,v_X(y))K_X^{-1/2}Q_X(F_0(y,v_X(y)))K_X^{-1/2}.
\]
It is uniformly bounded in operator norm: bound the tangential term using the high phase weighted gradient and the normal term using the low phase \(j_n^2/\eta\). We have proved
\[
 \left\|K_X^{-1/2}(K_B-K_X)K_X^{-1/2}-\int_{\Gamma_0} A_X(y)w(y)dS_0\right\|
 \le C \int_{\Gamma_0}|w|^{3/2}.
\]
Its expected error is \(O(h^{3/2})\) from the \(L^4\) fit, and \(K_B\) and \(K_X\) are comparable by the same bi-Lipschitz phase transport. No perturbative expansion with uncontrolled supremum error is used.

## 3. Heavy-tailed collar and conditional exact mean

Sample y uniformly on the fixed backbone area, then t independently from the symmetric normalized density
\[
 r_h(t)\asymp h^{-1}(1+|t|/h)^{-2},\qquad |t|<t_*,
\]
where \(t_*>0\) is fixed, contains all possible |w|, and the prescribed coordinate \(F_0(y,v_X(y)+t)\) remains inside the known chart tube. Read B's bit there with the following signed real debiasing rule. At precision \(J=\lceil\log_2(1+|t|/h)\rceil\), privately choose \(S\ge1\) with \(\Pr(S=s)=2^{-s}\). In one same-site stream let \(M_s\) be the majority of the first \(n_s\) reads, where \(n_s\) is the smallest odd integer at least \(8(J+s+3)/g^2\). Read \(n_S\) and return \(Z=M_0+2^S(M_S-M_{S-1})\). Conditional Hoeffding gives \(\Pr(M_s\ne f_B)\le2^{-4(J+s+3)}\). The response kernels permit coupling to prefixes of a conceptual infinite stream independent of the private S, because only the prescribed site and past transcript are disclosed. The mean telescopes to \(f_B\), and the conditional variance is at most
\[
 8\cdot2^{-4(J+3)}
   \left[1+\sum_{s\ge1}(2^{-4s}+2^{-4(s-1)})\,2^s\right]
 <2^{-4J}/128 .
\]
This uses no conditional independence assumption, just known positive gap and the undisclosed cutoff. It is not a finite exact 0/1 decoder.

Put \(Y=(1+Z)/2\). Up to multiplying by the total backbone area, the correction draw is the matrix \(A_X(y)[Y-1_{\{t<0\}}]/r_h(t)\). Its exact conditional mean equals the target stress correction. Its conditional second moment (given the fitted geometry and previously observed history) is bounded by
\[
 C h^2 \left[1+\int_{\Gamma_0}(|w(y)|/h)^3\,dS_0\right].
\]
Indeed the square of its exact sign difference occurs only between 0 and w(y), and integrating \(r_h^{-1}\) over this interval gives \(C h^2(1+(|w|/h)^3)\). The artificial noise contribution integrates at most \(C\int h(1+|t|/h)^{-2}\,dt=O(h^2)\) since \(2^{-4J}\le(1+|t|/h)^{-4}\). Averaging over the geometry gives \(C h^2\) as claimed. Martingale orthogonality then bounds the mean-square matrix estimation error after N draws by \(C h^2/N\). Its mean is the shape linear term even when the sensor changes its rate in response to earlier reads.

Both J and S have uniformly exponential tails: the offset law gives \(\Pr(J\ge j)\le C2^{-j}\) and S is geometric, independently drawn with private random bits. The total raw-read length of N samples has a deterministic abort cap \(C g^{-2}N\) exceeded with probability at most 1/64, for a large fixed C, by Markov's inequality (or a geometric moment bound); the ideal-stream analysis is coupled to all runs not aborted. Do not silently truncate an individual signed estimate and claim exact unbiasedness. Let \(N\asymp h^{-m/2}\). Choosing \(h\asymp c\epsilon^{4/(m+4)}\) with small fixed c makes stochastic error \(O(h^{1+m/4})\) and shape error \(O(h^{3/2})\) both at most epsilon with standard fixed success probability, since \(m\le2\). Chebyshev for the correction and Markov for the shape remainder apply to the above unconditional-in-fine-data moments. This gives the claimed per-run deterministic cap. To obtain confidence \(1-\alpha\), repeat whole runs with fresh private randomness. Each run has bad-output probability bounded conditional on all earlier runs, so a conditional Hoeffding bound gives a majority of accurate runs. Entrywise medians in a shared normalized metric are not necessary: choose any estimate with a majority of peers in a Loewner factor O(ε), if one exists. Accurate estimates have this mutual relation, and any selected estimate's majority intersects the accurate majority. Adjust per-run constants to make the final factor \(1\pm\epsilon\). This selection needs no evaluation of the true \(K_B\).

## 4. Matching accuracy and gap powers at contrast two

Use a fixed flat laminate with one flat upper interface, and pack \(M\asymp h^{-m/2}\) equal-size disjoint smooth bumps on it, radius proportional to \(\sqrt h\) and height \(a h\) with a sufficiently small fixed a. The corresponding coefficients are reach-admissible and a chosen query depends on at most one latent bump bit, on regions of known geometry. Under the two priors let these bits be IID with means \(1/2\pm u\), \(u=c_0/\sqrt M\) and large fixed \(c_0\). At a normal load the reference flux is a nonzero constant on that interface, so the linear correction is a fixed positive constant times \(a h\) times the average bit. The uniform shape remainder above is \(O((a h)^{3/2})\). The two priors' binomial concentration yields separation of the scalar conductivities of order \(a h/\sqrt M\); in d=3 choose a small enough that the remainder has lower coefficient at the same exponent, and in d=2 the remainder has smaller scale. This gives a constant-confidence testing reduction for \(\epsilon\asymp h^{1+m/4}\). It applies to a fixed nondegenerate reach range in which these laminate perturbations fit; as usual a class forced to be homogeneous cannot have the claimed lower bound.

For a raw symmetric gap-g channel with \(g\le1/2\), all predictive label probabilities stay in [1/4,3/4]. At an informative query in bump i, given a finite adaptive past and the algorithm's private seed, that bit's posterior under prior mean θ is \(\theta L/(1-\theta+\theta L)\) with its site likelihood ratio L. This holds because query locations along the conditioned transcript are fixed and the likelihood factors in the product prior by bump bit. The derivative in θ is at most \(1/(4\theta(1-\theta))\) for every L, so the conditional actual predictive label probabilities differ by at most \(Cgu\). Per-read transcript KL is therefore \(O(g^2u^2)\), using the nondegenerate interval. Uninformative locations contribute zero; adaptive repeats are included. Summing by the chain rule and applying Pinsker gives necessary \(N\gtrsim g^{-2} M\), the claimed powers. This lower-bound channel is IID; the upper bound used a strictly more permissive conditional-noise model.

Run python3 exact-check.py | cmp - exact-replay.txt for exact geometric-series, conditional-MSE, and sample exponent arithmetic. It does not replace independent review of the continuum PDE or a metrology experiment.
