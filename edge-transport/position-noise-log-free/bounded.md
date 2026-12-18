# Log-free conductivity prediction with bounded position and label errors

Research draft; not peer reviewed. In dimensions d=2 or 3 use the accompanying positive-reach scalar conductivity theorem, with known phase conductivities \(1,\eta\), \(0<\eta\le1\), and fixed known reach floor \(\rho\). A nominal probe at x is now actually taken at a hidden point \(X\) with \(|X-x|_{\mathbb T^d}\le s\), for a known sufficiently small \(s\) in unit-period lengths. The position errors may be systematic, spatially dependent, or depend on the disclosed past and the prescribed x. Given X and the prior disclosed history the raw bit has conditional probability at least \((1+g)/2\) of being the actual phase label at X, for known \(g>0\). In particular, all that is used below is a conditional advantage when the entire uncertainty ball about the nominal point lies in one phase. No response kernel sees the undisclosed random bits specifying the cutoff of a still-running computation. The model does not assume independent jitters, known error distributions, registered specimens, or physically repeated exact actual coordinates.

**Result.** Write \(u=\max(\epsilon,s)\). For sufficiently small \(\epsilon,s\) (constants at fixed \(d,\rho\)), at confidence \(1-\alpha\), the entire effective tensor is approximated within relative error \(C_{d,\rho}u\) using a deterministic cap
\[
 C'_{d,\rho}g^{-2}u^{-2(d-1)/(d+3)}(1+\log(1/\alpha)).
\]
As always this is ideal query complexity, excludes evaluating reference candidates or solving PDEs, and its constants are uniform in \(0<\eta\le1\). For fixed sufficiently small positive reach and contrast two, the order-s error floor is unavoidable for arbitrary bounded position errors, even with perfect phase labels and unlimited queries. The accuracy/query powers at fixed confidence above that floor and in that nondegenerate small-reach range still have the matching lower from the exact-position subclass with fresh flips. There is no sharp assertion about reach dependence of the constants, exact trade-off for \(\epsilon\) equal to the floor coefficient, physical calibration, or actual manufacturing displacement.

## 1. Coarse and hierarchical comparisons with a known dead zone

The fixed coarse mesh diameter q of the accompanying log-free reference construction may be chosen so \(s\ll q\ll\rho\). Outside the s-neighborhood of the interface, the usual repeated-majority confidence holds. The fixed coarse grid yields all outside-band labels correct with probability at least 1−1/64 by conditional Hoeffding and a union bound over only these true stable sites. Treat grid labels inside that band as free, not as constraints on the true candidate.

The coarse signed surrogate still has error \(Cq\). Specifically:
- For each true interface point, probes nearest the two points at opposite signed distance \(3q\) along its normal have opposite true phase, are stable, and are within \(4q\) of the interface point. Their tested centers are at distance ≤7q, so some mixed opposite pair is close.
- Conversely, any observed opposite pair of centers at distance ≤7q either includes a point within s of the interface, in which case both are within \(s+7q\), or is actually opposite in phase and the connecting curve crosses the interface. Thus the detected mixed set has Hausdorff error \(Cq\).
- If a cube center's sign is misleading for a point of the cube, that point is within \(s+q\) of the true interface: if the center's exact label is opposite, use the path to it, otherwise the center was in the free band. Therefore combine the catalog distance with the observed cube-center sign to get the same uniform coarse signed accuracy. If the interface is absent phase labels are all stable at all centers; with correct majorities the catalog is empty. If the interface is nonempty reach dominates q and the first point above ensures a nonempty catalog.

Choose representations only from candidates consistent with these coarse labels **outside their own \(s\)-bands**, rather than requiring arbitrary near-interface labels to be exact. The true material belongs on the coarse good event. All consistent candidates share the same signed surrogate estimate, so the finite smooth-backbone and oriented single-graph argument in the accompanying theorem applies without modification. Fix the smooth backbone \(F_0(y,t)\). The true signed distance has transverse derivative bounded away from zero along those short known normal lines, uniformly between the two ends. This follows from the signed-normal agreement and Hessian bound in the same tube. Therefore a nominal comparison at height t is stable whenever \(|t-v_B(y)|>C s\).

In the hierarchy, a comparison that occurs inside \(C s\) of the true height may return either direction without affecting the required accuracy. If the initial interval contains v, ordinary midpoint bisection with all stable answers correct maintains \(v\in[\ell-Cs,u_{\rm end}+Cs]\) when its stored interval is \([\ell,u_{\rm end}]\): updating either endpoint uses precisely the admissible one-sided error \(Cs\). Choose the finest geometric scale \(h\asymp u^{4/(m+4)}\), \(m=d-1\), so \(s\le u\lesssim h\), and all levels' tolerances absorb \(Cs\). Choose the guard constant A in the clipped correction intervals to account for this extra known constant. Bad stable comparisons at any vertex have exactly the same conditionally exponential upper bound as before, while within-zone comparisons are not failure events. The local ancestor and finite L⁴-reference-fit argument is unchanged and yields
\[
 \mathbb E\int_{\Gamma_0}|w|^4\le C h^4,\qquad w=v_B-v_X.
\]
Hence the integrated shape remainder is again \(O(h^{3/2})\) in expectation. The fit is selected from the same known true reach-admissible class under this coarse consistency condition; it is not a substitution of the hidden probed positions for a single deterministic geometry.

## 2. Bounded expectation on the potentially unstable strip

Use the same heavy-tail offset law \(r_h(t)\asymp h^{-1}(1+|t|/h)^{-2}\) in a fixed collar centered on the fitted graph. At the resulting nominal point \(F_0(y,v_X(y)+t)\), a possibly unstable strip is
\[
 |t-w(y)|\le C s .
\]
Outside it the raw bits are conditionally correct with the known gap. Their actual fractional position or flip rate need not be estimated. Inside the strip the noise can be arbitrary; the algorithm cannot identify which points are there. An untruncated unbiased decoder is unsafe on this strip, because its majorities need not converge there and its variance could be infinite.

Use instead a **finite** randomized telescope. Put \(J=\lceil\log_2(1+|t|/h)\rceil\). For \(j\ge0\) denote by \(M_j\) the prefix majority on \(n_j\), the smallest odd integer at least \(8(J+j+3)/g^2\). Let
\[
 B=\max\{0,\lceil\tfrac14\log_2(h/u)\rceil\}.
\]
As before privately draw \(S\ge1\) with probability \(2^{-S}\); if \(S>B\) read only \(n_0\) and return \(Z=M_0\); otherwise read \(n_S\) and return \(Z=M_0+2^S(M_S-M_{S-1})\). Its conditional expectation is \(\mathbb E M_B\) **everywhere**, even for an arbitrarily changing bad-strip kernel, because the finite prefixes couple to the same history-dependent stream independent of the undisclosed cutoff. Thus the mean stays in [−1,1] on the possibly unstable strip. Outside the strip the difference from the true sign in absolute mean is at most \(2^{1-4(J+B+3)}\), and its conditional squared error around the true sign is \(O(2^{-4J})\), by the summable prefix-error bounds as in the original telescope. Inside the strip no Hoeffding estimate is used: since \(|M_S-M_{S-1}|\le2\), direct summation gives
\[
 \mathbb E Z^2
 \le 2+8\sum_{j=1}^B2^{j}\le C2^B .
\]
Expected raw reads are still at most \(8(J+5)/g^2+2\); S had geometric tail before truncation, and the offset-derived J has exponential tail under its sampling density.

As before \(Y=(1+Z)/2\), and one normalized matrix stress draw is (times the known total backbone area) \(A_X(y)(Y-1_{\{t<0\}})/r_h(t)\), where \(A_X\) is the known bounded stress density. Its conditional mean differs from the required stress integral by at most
\[
 C\!\left(s+h2^{-4B}\right)\le C'u .
\]
Indeed on the unstable strip its pointwise mean bias is bounded by a constant and the strip has length at most \(Cs\) per y. On the remaining offsets the pointwise bias decays as \((1+|t|/h)^{-4}\); integrate this against Lebesgue dt after the proposal density cancels. No reciprocal probability factor enters this mean estimate.

For the second moment retain the mother theorem's stable part, which averages to \(O(h^2)\). On the unstable strip, after one proposal density cancels,
\[
 \int_{|t-w|\le Cs}\!\!r_h(t)^{-1}\,dt
 \le C h s \left(1+(|w|/h)^2+(s/h)^2\right).
\]
Together with the unconditional L⁴ graph fit, the extra raw second moment term is \(O(2^B h s)\). It is at most \(C h^2\), because \(s\le u\le h\) and \(2^B\le C(h/u)^{1/4}\). In particular **the degraded mean is not paid for by blowing up the sampling variance**. This argument does not estimate or undo a truly systematic geometric displacement; it quantifies the resulting non-identifiability via s.

The conditional mean biases can change at every draw, but every one has the deterministic norm bound \(C'u\). Subtract each conditional mean, apply martingale orthogonality, then add back this bounded average bias. With \(N\asymp h^{-m/2}\) correction draws the stochastic error has root mean square \(O(h^{1+m/4})=O(u)\). Markov on the shape remainder and the total read length plus Chebyshev for the correction give fixed per-run confidence at deterministic cap \(C g^{-2}N\). Apply confidence amplification to whole runs as before, not to a shared possibly bad noisy fit. The transport, tensor normalization and comparison hold uniformly in contrast. This proof is intentionally d≤3; in higher dimensions additional nonlinear probes would have to tolerate the same positional failure, rather than using precise noisy bisection for their derivatives.

## 3. Why bounded shifts cannot be averaged away

At contrast two on the unit torus, let A be high in the slab \(0<z<1/4\) and B in \(0<z<1/4+s/2\), with a fixed convention on their interfaces. Both have two uniformly separated flat interfaces and meet any fixed sufficiently small reach prior. Material A always returns the phase at the nominal x. Material B uses x except for nominal points in the differing strip, where it moves the actual point farther in the z direction by \(3s/4\), so its actual phase equals the A nominal phase. Both positions meet the given bound and clean labels are permitted for every g. Thus the observable transcript laws are exactly identical, including for arbitrarily many adaptive nominal queries. The arithmetic directional conductivity parallel to both planes differs by \(s/4\), hence there is a fixed positive order-s relative ambiguity. This is not merely a simultaneous translation: the two phase fractions differ. If more independent external observations such as exact fraction are supplied, this particular simple obstruction need not apply, and no lower floor in that different model is asserted.

Run python3 bounded-check.py | cmp - bounded-replay.txt. The checker verifies finite telescoping for arbitrary prefix means, probability weights, scale inequalities and the slab arithmetic; it is not experimental data.
