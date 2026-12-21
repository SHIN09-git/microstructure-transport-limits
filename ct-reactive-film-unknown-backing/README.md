# Four modes identify the reactive film even when absorbing versus reflecting backing is unknown

Research draft, author-side checked. Keep the static product coating model of the [reflecting-film identification result](../ct-reactive-film-four-static-modes/README.md), but allow the backing to be either perfectly absorbing or perfectly reflecting. Four distinct exact mode admittances identify the backing and all three positive coefficients globally. If the absorbing backing is known in advance, only **three** distinct modes are necessary and sufficient. Three do not work uniformly for the unknown-backing class since it includes the earlier reflecting case. The unknown is one of these two idealized terminations; the result does not cover a continuum of finite Robin backing parameters, spatially heterogeneous films, measurements with unknown gain, or data near a noise floor.

## Curvature functions

Let f_R(z)=sqrt(z)tanh sqrt(z) for reflecting and f_A(z)=sqrt(z)coth sqrt(z) for absorbing, for z>0. The admittance is a f_J((mu+b lambda)/a), with a,b,mu>0. The second expression comes from fixing zero field at the back instead of fixing zero normal derivative. Both f are strictly increasing. Define G_J(z)=− f_J(z) f_J''(z)/f_J'(z)^2 and in this section parameterize z by t=2 sqrt(z), h=sinh t, c=cosh t. Then
\[
 G_R=\frac{h^2-th+t^2(c-1)}{(h+t)^2},\qquad
 G_A=\frac{h^2+th-t^2(c+1)}{(h-t)^2}.
\]
G_R first increases and then decreases, eventually approaching 1 from above, as proved in the parent and seen from its explicit formula. G_A strictly increases from 2/5 to 1. For the latter assertion the numerator of its t derivative with denominator (h−t)^3 is
\[
 N_A= -5 c h t+c t^2+h^2t^2+3h^2+h t^3-h t+2t^2 .
\]
Even power k>=4 has coefficient, after multiplication by k!, \(2^{k-3}(k^2-11k+12)+k^2(k-2)\). This is zero for k=4,6,8, positive at k=10 and strictly positive thereafter; also lower orders vanish. Thus the derivative is strictly positive and its limits give the range.

For comparing films across types put y_J=f_J(z) and let L_J=dG_J/d(log y_J). From y_J in the t parameter,
\[
 L_R(t)=\frac{t h\,N_R(t)}{(h+t)^4},\qquad
 L_A(t)=\frac{t h\,N_A(t)}{(h-t)^4},
\]
where N_R is the numerator in the parent. We need a stricter matching-level fact:
\[
 G_R(t_R)=G_A(t_A)\in(2/5,1)\quad\Longrightarrow\quad L_R(t_R)>L_A(t_A).
\]
Here t_R is necessarily on the increasing branch (since on the falling branch G_R>1).

## Exact compact and analytic tail verification

The accompanying checker proves this fact by a finite rational interval cover, plus a tail bound. At equal levels in (2/5,1) the reflecting t lies inside [1.65,3.45]. This follows from endpoint inequalities, the parent unimodality, and the reflecting limit. On this compact segment L_R>3/10, independently verified over 900 subintervals. For absorbing t_A in [0,7], subdivide that interval into 350 bins; use the strictly monotone curvatures to associate each bin with a certified reflecting interval, then compare an upper bound for L_A with a lower bound for L_R. The test passes strictly for every bin. All operations use exact rational arithmetic. Near absorbing t=0, divide out the removable powers (h−t)/t³ and the t^6,t^10 zeros in the two numerators before bounding; direct floating subtractions there would not prove the signs.

In detail, the factored computations are polynomial Taylor interval evaluations with all coefficients rational through raw order 80. The remainder for each series, including normalized series with a removable zero, is bounded by 10^-22 uniformly for |t|<=7: raw coefficients in absolute value are bounded by 2^k k²/k!, the ratio for subsequent parity terms is less than one half beyond order 80 at this radius, and the normalized powers can only reduce that tail bound at its maximum radius 7. For signed reflecting coefficients use independent monotone bounds on the positive and negative partial sums. The exact checker proves the interval-containment inequalities, not just inequalities at sampled midpoints.

For t_A>=7, use h>=e^t/2.01 and c/h<1.001. By grouping −5 c h t with (t²+3)h² and bounding c>=h in that negative term, we obtain
\[
 L_A(t)\le
 \frac{t[(t^2-5t+3)/h+(1.001t^2+t^3)/h^2+2t^2/h^3]}
      {(1-t/h)^4}
 <3/10 .
\]
Each numerator term after substituting 1/h<=2.01e^-t decreases for t>=7, as does t/h's upper bound. For the first one, differentiate t(t²−5t+3)e^-t and use the resulting cubic (strictly negative after 7); the remaining terms are decreasing powers times their exponentials. Evaluate with e^7>1090 for the last strict bound. This completes the comparison for all t_A.

## Consequences by Rolle's theorem

Let h_J=f_J^-1. For two films of different backing, equality of their outputs reduces to comparing \(\Phi(z)=h_A(r f_R(z))\) with an affine function of z on its natural domain r f_R(z)>1, for a fixed positive prefactor ratio r. Its curvature sign is the sign of \(G_A(\Phi(z))-G_R(z)\), as in the same-backing proof. At levels G_R<=2/5 this sign is positive and at G_R>=1 it is negative. In the remaining level range let y_A(y_R) be the unique absorbing output at the same level G. The slope comparison proved above implies
\[
 {d\over d\log y_R}\log\!\big(y_A(y_R)/y_R\big)=L_R/L_A-1>0.
\]
Thus the curvature sign, which is positive exactly when r>y_A(y_R)/y_R, can change only once. The comparison is restricted to the common inverse-function domain, which is an interval and contains every point between any measured equality points. Hence Phi minus an affine function cannot vanish at four distinct arguments by Rolle twice. Different backing is excluded.

For two absorbing films alone, if their a differ exchange the labels so r>1. Then h_A(r f_A(z))>z and the strict increase of G_A gives strict convexity of this inverse-composition, so even three distinct zeros against any affine function are impossible. If a agrees, two distinct modes determine mu,b because f_A is increasing. Two measurements alone leave a local one-parameter family: vary a a little, invert the two observations with h_A, and positivity of mu,b persists near the original positive tuple. Thus three are necessary in general for the known absorbing case. For reflecting against reflecting, the established four-mode theorem applies.

Finally, the exact data requirement matters. Even at identical coefficients, the two backing signals differ by
\[
 a\sqrt z\,(\coth\sqrt z-\tanh\sqrt z)
 =2a\sqrt z/\sinh(2\sqrt z),\qquad z=(\mu+b\lambda)/a .
\]
A strongly attenuating film is consequently exponentially difficult to identify from finite-precision admittance; four mathematical reads are not four measurements with guaranteed useful precision. Exact compact bounds and absorption-versus-reflection classification should not be extrapolated to three-dimensional disordered coatings or unknown backing laws.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
