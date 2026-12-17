# Rounded edge contacts between anisotropic grains, at arbitrary relative rates

Research draft, not peer reviewed. Fixed convex face-to-face periodic polyhedral tiling; fixed uniformly positive definite grain and core tensors. Original high cells carry \(H_c\), low cells \(\eta B_c\). Choose disjoint tapered radius tubes \(R_j(t)=\kappa\min(t,\ell_j-t)\) as in [the scalar rounded law](rounded-multiterminal.md); the central disk \(r<\lambda_j R_j(t)\) has coefficient \(C_j\) for a high bridge or \(\eta C_j\) for a low gap. All \(C_j\) are fixed SPD. Different \(T_j=\log(1/\lambda_j)\) tend to infinity at unrelated rates as \(\eta\to0\). An unchanged contact means \(T_j=\infty\). The graph terminals are original face-connected high sectors. Write \(M_j,L_j\) for the in-plane radial Schur masses and inverse-angular-resistance cycle matrix of [the sharp anisotropic contact law](anisotropic-contacts.md). Allow axial coupling in all grain tensors.

## Statement

Let \(\omega>0\) run over square roots of positive eigenvalues of \(M_j^{-1/2}L_jM_j^{-1/2}\). In the eigenbasis use the coefficients
\[
  d_{j}(\omega)=\epsilon\omega
  \begin{cases}\tanh(\epsilon\omega T_j)&\text{gap},\\
                \coth(\epsilon\omega T_j)&\text{bridge},
  \end{cases}\qquad \epsilon=\sqrt\eta.
\]
The constant mode is assigned zero in both cases. Reconstruct \(D_j\) by congruence with \(M_j^{1/2}\). These are positive definite on the quotient by constant terminal vectors. They are comparable, on that quotient, to
\[
 b_j=\begin{cases}
       \min(\eta T_j,\epsilon)&\text{gap},\\
       \max(T_j^{-1},\epsilon)&\text{bridge}.
     \end{cases}
\]
For a direction \(e\) orthogonal to every original high-face winding, if an original high face-or-edge winding contributes to \(e\), then
\[
 k_{\eta,\lambda}(e)\sim G_e(D),\qquad
 G_e(D)=|\mathrm{period}|^{-1}
      \min_{\text{face-compatible affine-periodic }z}
                 \sum_j \ell_j z_j^\top D_j z_j .
\]
This is a relative asymptotic at fixed tiling and tensors, uniform along all such sequences of rates; it does not give a lower rate of convergence. No reciprocal formula or pointwise axial Schur reduction is used. If no face-or-edge winding contributes, \(k\) is of order \(\eta\) for fixed \(e\ne0\). If a high-face winding contributes, \(k\) is of order one. Unchanged or uniformly nondegenerate end tensors affect no leading modal multiplier.

## Local annulus lower limits

Fix a trimmed axial interval inside one edge and a sufficiently small constant outer radius \(R_*\). Use a constant-radius annulus; the actual interface is at log distance \(T+O(1)\), uniformly on this interval. For the lower annulus take its inner radius a fixed factor larger than all actual core radii on the trimmed interval. At each axial section the outer part of the core-to-annulus collar has bounded log thickness, and in a bridge all nominal high sectors are joined immediately inside that collar. Uniform transverse \(H^1\) Poincaré and trace, after scaling each section by its own actual core radius, give
\[
 \int_I |P\overline U_{\rm in}(t)|^2dt \le C E_{\rm collar}
\]
in the bridge case. Here \(P\) projects off constants, the bar takes the sectoral means on the constant inner circle, and the right side is the collar/core transverse energy (with its actual tensors); the core and the high parts of the collar have ellipticity bounded below. A fixed ratio of radii and fixed angular sectors suffice for the uniform constant. Low material in the unused collar sectors is not needed. At the outer radius the means are the input traces. The proof below applies along any bounded normalized-energy sequence with these outer means converging in \(L^2_t\). One may first subtract an axial-dependent common reference only when it is known not to affect the scaled axial argument; in the proof here we subtract a **constant** and bound the common mode from its outer traces.

For finite positive limit \(\epsilon T\to s\), or \(\epsilon T\to\infty\), scale \(\xi=\epsilon\log(R_*/r)\) and energy by \(\epsilon\). The high vector is \((-U_\xi,U_\theta/\epsilon,rU_t/\epsilon)\) and the low vector is \((-\epsilon U_\xi,U_\theta,rU_t)\), as in the sharp anisotropic proof. Weak limits on compact strips have zero axial component since \(r/\epsilon\) tends to zero uniformly away from \(\xi=0\), by distributional integration in \(t\) with bounded \(U\). The low radial weak component vanishes there too. High sector means retain both endpoint traces when \(s<\infty\): rescale the varying interval linearly to its limit, use the \(H^1_\xi(L^2_t)\) bound in the high sectors, then take weak traces. High \(U_\theta\) tends to zero and low angular traces are controlled by their adjacent high traces. The bridge collar inequality gives \(P h(s,t)=0\); for a gap we drop the core and leave the final endpoint free. The in-plane Schur and weighted angular minimizations give the limiting quadratic integral
\(\int(h_\xi^\top Mh_\xi+h^\top Lh)\,d\xi\).
In the infinite case use each finite strip first and exhaust; no endpoint condition at infinity is needed. Diagonalization gives the claimed modal limit.

For \(\epsilon T\to0\) use \(s'=\log(R_*/r)/(T+O(1))\) on \([0,1]\); write \(T\) for this effective log thickness below. In a short bridge divide energy by \(1/T\). The vectors are respectively
\[
 (-U_{s'},TU_\theta,TrU_t), \qquad
 (-\epsilon U_{s'},\epsilon T U_\theta,\epsilon TrU_t).
\]
Discard all low contributions in the lower bound. The high angular modes collapse and the axial weak component vanishes on compact \(s'>0\). Collar joining forces common final value, so the radial Schur energy has minimum \(\min_c (z-c1)^\top M(z-c1)\). This is the claimed short-bridge coefficient because \(d(\omega)T\to1\).

In a short gap divide by \(\eta T\). The vectors are
\[
 (-U_{s'}/(\epsilon T), U_\theta/\epsilon,rU_t/\epsilon),\qquad
 (-U_{s'}/T,U_\theta,rU_t).
\]
The high sector means freeze at their outer values; high angular fluctuations tend to zero. Discard the high axial term along with all high energy in this lower bound, without requiring \(r/\epsilon\to0\) (it need not tend to zero here). The two nonangular low components converge weakly to zero on compact \(s'>0\): for the radial part integrate by parts with coefficient \(1/T\), and for the axial part use \(r=R_* e^{-Ts'}\). Low fields are bounded by angular control and a high endpoint, as in the positive crossover case. The remaining energy is \(z^\top L z\) per unit axial length. Indeed \(d(\omega)/(\eta T)\to\omega^2\). Each lower argument uses semicontinuity on compact strips followed by exhaustion. The trace anchoring and the radial or angular weak statements rely only on the nominal annulus, not on a fictitious constant-radius core.

## Local upper and global gluing

On an entire tapered annulus use the ideal modal minimizer in log radius \(\tau\) with free final endpoint for a gap and all nonconstant modes zero at the final endpoint for a bridge. The \(\tau\)-derivatives obey \(|h'|\le C b|Pz|\) and \(|h''|\le C\eta |Pz|\) in all regimes; for an infinite interval this uses exponential profiles. The simple hyperbolic solutions verify these inequalities, for example the bridge mode is a sinh ratio with maximal derivative at \(\tau=0\). For each high sector add the angular corrector \(h_i' g_i(\theta)\) with a bounded cutoff to zero on the first log unit and, for a bridge, on the last log unit. Here \(g_i\) is the same in-plane primitive \(H_{r\theta}/H_{\theta\theta}\) as in the unrounded law. Low gaps interpolate the actual adjacent traces in the \(B_{\theta\theta}^{-1}\) angle coordinate. The sign is \(+h_i'g_i\) because the radial logarithmic gradient points inward.

The correction has \(o(b)|Pz|^2\) energy error uniformly in the three regimes. For clarity, \(\int |h'|^2\le C b |Pz|^2\), \(\eta\int |Ph|^2\le C b |Pz|^2\), and \(\int |h''|^2\le C\eta b |Pz|^2\) by the modal equation (also for the long tails). Missing the square completion in one or two unit cutoff intervals costs \(O(b^2)|Pz|^2\). The correction's radial derivative, and the low radial or radial-angular terms, are bounded using those three integrals and Cauchy–Schwarz and therefore cost \(o(b)|Pz|^2\). The high axial taper terms are \(O(b^2)|Pz|^2\): physical transverse area weights them by \(e^{-2\tau}\) after cancelling \(R'/R\), using \(|h'|=O(b)|Pz|\), \(|h''|=O(\eta)|Pz|\). Low axial taper terms carry an additional \(\eta\) and also are negligible. Any cross term with axial gradients is \(o(b)|Pz|^2\) by the energy bound and Cauchy–Schwarz. For gap cores the pinned angular trace is bounded in piecewise \(H^1\) by \(C|Pz|\); a radial extension through the core costs \(O(\eta)|Pz|^2=o(b)|Pz|^2\). Bridge cores have constant trace and need no energy. Same-sector boundary gluing at cone centers and along grain interfaces is precisely the interpolation of the [scalar](rounded-multiterminal.md) and [sharp anisotropic](anisotropic-contacts.md) proofs: at outer radius every high trace is constant, derivatives away from tubes in the high phase vanish except for vertex angular corrections, and low-energy gluing has \(O(\eta)\) cost for bounded grain values. Equivalence to the scalar quadratic controls all resulting correction terms; high correction costs on each tapered cone carry the per-contact \(|Pz_j|^2\) factor. One can also use the global interpolation in the sharp anisotropic proof directly, with the scalar exponential profile replaced by the truncated modal profile and its same or smaller squared-volume departure \(O(b_j^2)|Pz_j|^2\).

Graph minimizing values in the fixed fundamental-domain face quotient can be chosen uniformly bounded. One proof is the finite weighted spanning-forest formula for least squares of an affine graph: with positive off-diagonal conductances the voltage fit is a convex combination of tree fits, with each tree fit a bounded sum of the finitely many affine jumps. The matrices \(D_j\) really are Laplacians: their one-dimensional representation is minimization of a Dirichlet form with positive radial diffusion and angular jump conductances (with zero or contracted final boundary). Clamping a test function loses no admissibility and does not increase its energy; polarization, or disjoint positive and negative parts, gives nonpositive off-diagonals in its trace form. Quotienting face components preserves the graph property. For disconnected components fix each additive gauge separately. Alternatively take scalar minimizers on a finite affine graph and use the elementary cut maximum principle (integer lifts are bounded): a proper gap in the ordered vertex potentials exceeding the largest affine jump would make all currents across that cut flow strictly in the same direction, impossible at stationarity. Both methods bound every gauged potential by a constant depending only on the finite graph and e.

Consequently the total upper error is \(\sum_j o(b_j)|Pz_j|^2+O(\eta)=o(G_e(D))\) in the active case: all \(b_j/\eta\to\infty\) and the unit-weight graph's minimum on the same affine set is fixed positive. Without an active contact all terminal differences can be made zero exactly and only \(O(\eta)\) remains; uniform ellipticity after dividing by \(\eta\) gives the reverse bound. For high-face winding, take a fixed high corridor avoiding all truncated edits for the lower bound and use the affine test for the upper bound.

For the active lower bound, choose nearly optimal continuum fields of energy \(E=O(G_e(D))\to0\), take representative high values on fixed interior sets, and use fixed high paths avoiding the edits to identify face-connected values in \(L^2\) up to \(O(\sqrt E)\). On every trimmed tube the same trace estimate gives the outer arc means within \(O(\sqrt E)\) in \(L^2_t\) of a face-compatible affine assignment \(z_j\) built from those interior values. Constants can depend on trim size. Uniform scalar ellipticity and the elementary scalar annular bound imply \(b_j|Pz_j|^2=O(E)\); to see this, first bound the outer projected means by their scalar contact energy (shifted log radius by \(O(1)\)), then use \(b_j E=o(E)\). For each contact pass to a subsequence of \(a_j=b_j|Pz_j|^2/E\); terms with \(a_j\to0\) contribute \(o(E)\) to the target sum. For any other contact normalize by \(|Pz_j|\) and subtract the constant terminal mean. The normalized outer trace error is \(O(\sqrt{b_j/a_j})=o(1)\), normalized energy divided by \(b_j\) is bounded, and the preceding local lower limits apply. Finite contact count allows a common subsequence, including a limit of \(\epsilon T_j\) for each. If the continuum bound failed by a fixed relative amount, the same argument along that failing sequence (then taking trim sizes arbitrarily small) would contradict \(G_e(D)\le|\mathrm{period}|^{-1}\sum_j\ell_j z_j^\top D_jz_j\). Thus for fixed nondegenerate tensors the independently differing rates cause no hidden relative loss. This argument does not give a rate uniform as tensors lose ellipticity, angles degenerate, or the period grows.

## Checks and scope

The scalar Robin outer-flux calculation, and the short-gap projection onto \(L\) and short-bridge projection onto \(M\) modulo constants, can be checked by running the supplied script for a heterogeneous three-terminal prism. It checks identities of the reduced problems, not the continuum convergence rate. See the main two references in [the sharp anisotropic](anisotropic-contacts.md) and [scalar rounded](rounded-multiterminal.md) notes for earlier geometric reductions and literature scope.
