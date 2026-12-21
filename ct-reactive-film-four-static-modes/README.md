# Three static modes can fail, four suffice for an exact reflecting-back reactive film

Research draft, author-side checked. In a standard product reactive coating with unknown normal coefficient a, surface coefficient b and reaction parameter mu, **any four distinct exact static mode admittances identify all three positive parameters**. But no deterministic adaptive protocol with only three such scalar reads can identify them globally. This includes the nominal three-input/three-unknowns experiment. An explicit pair agrees at lambda=0,1,4 while disagreeing at lambda=9. The claim is for the exact film model with a known reflecting back and known surface mode eigenvalues, not arbitrary profile coatings or a calibration of an actual experiment.

## 1. Product film and observable

Let v live on Gamma × [0,1], with known surface geometry and equation
\[
 -a v_{tt}-b\Delta_\Gamma v+\mu v=0,\quad v(0)=u,\quad v_t(1)=0,
 \qquad a,b,\mu>0.
\]
At surface eigenvalue lambda of -Delta_Gamma the inward admittance relative to its trace u is
\[
 Y(\lambda)= a f((\mu+b\lambda)/a),\qquad
 f(z)=\sqrt z\,\tanh\sqrt z .
\]
This follows by solving the constant-coefficient normal ODE with reflecting back. It is a nonlocal surface boundary description in general, not a fitted local Robin value; all reads are taken in the same static model. Such effective coating operators have an existing literature; see for example [Effective boundary conditions for the Fisher–KPP equation on a domain with 3-dimensional optimally aligned coatings](https://www.sciencedirect.com/science/article/abs/pii/S0022247X2401093X) for a different thin-layer setting and boundary/operator context. This note does not assert a new thin-layer derivation.

## 2. Four exact modes are sufficient

Define G(z)=−f(z) f''(z)/f'(z)^2. It is strictly increasing and then strictly decreasing on the positive axis, with a unique maximum. To verify this explicitly, set t=2 sqrt(z), h=sinh(t), c=cosh(t). Direct differentiation gives
\[
 G(z)=\frac{h^2-th+t^2(c-1)}{(h+t)^2}.
\]
The numerator of the t-derivative, with denominator (h+t)^3, is
\[
 N(t)=\tfrac52t\sinh(2t)+t^2\cosh t-\tfrac12(t^2+3)(\cosh(2t)-1)
             +(t^3-t)\sinh t-2t^2 .
\]
Its t^k coefficient times k! for even k>=4 is
\[
 2^{k-3}(-k^2+11k-12)+k^2(k-2).
\]
Lower coefficients vanish. These are positive for k=4,6,8,10 and strictly negative for every even k>=12: use k²−11k+12>=k²/6 and 2^{k-3}>6(k−2) in that range. Therefore N(t)/t^10 is strictly decreasing for t>0 by its series, with opposite limits at zero and infinity. This proves the unimodality, with strict derivative signs.

If two parameter triples have different a, interchange them to set their prefactor ratio r>1. Let h_f denote f^-1 and define Phi_r(z)=h_f(r f(z)). Equality of the measured outputs is equivalent to Phi_r of one affine argument in lambda being another affine argument. Differentiating,
\[
 \operatorname{sign}\Phi_r''(z)=
 \operatorname{sign}(G(\Phi_r(z))-G(z)).
\]
Since Phi_r(z)>z and is increasing, the latter sign is positive before both arguments reach the maximum of G, negative once both have passed it, and passes through zero exactly once while the two arguments straddle it. In that middle interval the first term strictly decreases and the second strictly increases. Therefore Phi_r−(affine function of z) cannot have four distinct zeros by Rolle's theorem twice. This excludes different a. When a agrees, f is strictly increasing and already two distinct modes determine the affine argument, completing uniqueness.

For any fixed four distinct mode values the inverse is Lipschitz on the image of a compact positive parameter box. To see the nonsingular local part, a linear dependence of the three parameter derivatives would require f/f' to be affine at four distinct argument values (unless delta a=0, which directly forces both remaining derivatives zero). But (f/f')'=1+G and hence its second derivative has exactly one zero. This is the same Rolle obstruction. Bound the least singular value below and the Hessian above uniformly on the compact box; injectivity and compactness handle parameter pairs separated by a fixed distance. This does not yield a uniform conditioning across arbitrarily opaque films.

## 3. Why three fail even if mode selection is adaptive

After the first two distinct readings, order their modes lambda_0<lambda_1, let the lower measured value be Y_0>0 and the higher one rY_0, r>1. Consider the continuous parameter family indexed by u>0:
\[
 a(u)=Y_0/u,\quad
 b(u)=\frac{a(u)[h_f(ru)-h_f(u)]}{\lambda_1-\lambda_0},\quad
 \mu(u)=a(u)h_f(u)-b(u)\lambda_0 .
\]
Choose r close enough to one that (r²−1)lambda_0/(lambda_1−lambda_0)<1. Then mu(u)>0 for every u: the elasticity z f'(z)/f(z)=1/2+sqrt(z)/sinh(2sqrt(z)) lies between 1/2 and 1, giving h_f(ru)/h_f(u)<=r². A deterministic protocol's first value can be fixed at 1; once it chooses its second distinct mode, give it the appropriate second value so the ordered ratio is this r. This is compatible with the entire family.

For whatever third nonnegative distinct mode it then chooses, write chi=(lambda_2−lambda_0)/(lambda_1−lambda_0), so chi is different from 0 and 1, and let
\[
 F_\chi(u)=Y(\lambda_2)/Y_0 =
 {f((1-\chi)h_f(u)+\chi h_f(ru))\over u}.
\]
Its limits at zero and infinity are l=1+chi(r−1) and m=sqrt(1+chi(r²−1)), respectively. The argument is positive by the chosen bounds. Moreover the large-u dependence approaches the second limit from the side **opposite** the first limit:
- If chi>0, use h_f(u)=u²+4u²e^{-2u}(1+o(1)), obtained by inverting x tanh x=u. Since m>1, F_chi(u)=m+(2/m)(1−chi)e^{-2u}+o(e^{-2u}). Meanwhile m²−l²=chi(1−chi)(r−1)².
- If chi<0, then 0<m<1. The tanh tail of f contributes −2m e^{-2m u}, which dominates the O(e^{-2u}) square-root adjustment; thus the limit is approached from below, while l>m.

In every case continuity yields some third value attained at two distinct positive u. The deterministic protocol receives identical first, second and third values from distinct physical parameter triples; repeated modes add no information. This argument does not give a single pair simultaneously defeating every randomized choice of modes.

For a concrete rational target, Y(0),Y(1),Y(4)=(1,2,18/5). The scalar equation h_f((18/5)u)−4h_f(2u)+3h_f(u)=0 has distinct roots bracketed in (0.8492,0.8494) and (2.8262,2.8266) by exact exponential bounds. Their reconstructed admittances at lambda=9 are in (5.23,5.24) and (5.27,5.29). No optimization tolerance is used to assert the three equal readings.

## 4. Conditioning and optional time-frequency calibration

Keeping the products a mu and a b fixed while replacing (a,mu,b) by (c a,mu/c,b/c) produces films with exponentially close relative outputs as sqrt(mu/a) becomes large on both. The common leading value sqrt(a(mu+b lambda)) is insensitive to that rescaling, and only the tanh tail separates them. Exact four-mode identification does not promise that four noisy measurements suffice in this saturated regime. If a is calibrated independently, two exact static modes already recover mu and b by inversion. If a positive storage coefficient c_s enters only through mu+c_s s at positive-real Laplace s, one extra nonstatic admittance identifies c_s after static calibration, under that same model; this is not inferred for arbitrary joint unknown dynamic profiles.

The checker verifies the curvature coefficient signs and exact ambiguity brackets. It does not certify physical film parameters from measurements.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
