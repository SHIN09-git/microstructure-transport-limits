# Finite reactive backing: exact calibration and a cubic instability near perfect absorption

Research draft, author-side checked. Extend the [binary reflecting/absorbing backing diagnostic](../ct-reactive-film-unknown-backing/README.md) to a finite Robin termination. If the two leading coating products are calibrated, just two exact static mode admittances identify the remaining normal scale and backing strength, even when one mode is perfectly impedance matched. However near a perfectly absorbing back the best uniform inverse rate is **cube root**, because the first-order change of reciprocal backing strength is hidden by a compensating change in normal scale. On any compact range of the intrinsic coating products and normal scale, four suitably chosen modes even suffice without product calibration, including both ideal back limits; the choice uses two sufficiently high and two fixed low modes. This is neither a guarantee about four arbitrary modes nor a promise of good signal-to-noise at depth.

## 1. Exact reflection relation

On Gamma×[0,1] take the static product coating with positive normal coefficient a, tangent coefficient b, reaction mu and the back condition a v_t(1)+H v(1)=0, H>=0 (H=infinity means a zero back value). At mode lambda>=0 define bulk products P=ab, Q=a mu, characteristic admittance D(lambda)=sqrt(P lambda+Q), and t=2/a. The measured surface admittance satisfies
\[
 \mathcal R(D)=\frac{Y-D}{Y+D}
 =\frac{H-D}{H+D}\exp(-tD).
\]
This follows by solving the two normal exponentials with the tail condition. In particular H=0 is reflecting, H=infinity absorbing, and H=D gives exact matching Y=D independent of t. The measured reflection here is a convenient derived scalar, not a direct laboratory reflection coefficient.

For exact data at arbitrarily high modes the products can themselves be recovered: P=lim Y²/lambda and Q=lim(Y²−P lambda), since |Y−D|<=2D exp(−tD)/(1−exp(−tD)). Also t=−lim log|mathcal R|/D, since the rational factor tends to −1 for every finite H and is +1 for H=infinity. A remaining exact mode then gives H from its rational factor. This establishes infinite-schedule identification without assuming the product calibration. The finite design below requires separation of its high and low modes.

## 2. Two calibrated modes, including zero residual

Suppose P,Q are known and D_1<D_2. The two residual signs specify H's sector relative to D_1,D_2, including equality. If one residual is zero then H is that D and the other nonzero residual determines t. Otherwise eliminate t by taking the difference of normalized logs: it determines
\[
 F(H)=\frac{\log|(H-D_1)/(H+D_1)|}{D_1}
      -\frac{\log|(H-D_2)/(H+D_2)|}{D_2}.
\]
Its derivative is \(-2(D_2^2-D_1^2)/[(H^2-D_1^2)(H^2-D_2^2)]\), strictly signed within each sector. In the all-positive sector the perfectly absorbing endpoint is the unique limit H=infinity. Recover t from either nonzero residual. One calibrated mode cannot generally determine two unknowns, and a zero residual determines H but leaves t invisible at that mode.

For finite H the ordinary map (H,t) -> (R(D_1),R(D_2)) has determinant
\[
 e^{-t(D_1+D_2)}\frac{2D_1D_2(D_2^2-D_1^2)}
 {(H+D_1)^2(H+D_2)^2}>0 .
\]
This holds at a zero residual as well. Together with global injectivity it gives a Lipschitz inverse on compact finite-parameter boxes at fixed distinct calibrated modes. The exact algebraic checker verifies this two-mode determinant.

## 3. Sharp loss of conditioning at an absorbing back

Parameterize the high-H sector by u=1/H, including u=0. Hold the two calibrated positive D_i fixed and assume uD_2<=theta<1. Then the positive reflected residues give
\[
 Z_i=-D_i^{-1}\log \mathcal R(D_i)
     =t+\frac{2}{D_i}\operatorname{artanh}(uD_i).
\]
Consequently
\[
 Z_2-Z_1=2\sum_{j\ge1}\frac{D_2^{2j}-D_1^{2j}}{2j+1}\,u^{2j+1}.
\]
All coefficients are positive, and the first power is cubic. The derivative in u is comparable to u² on the stated sector. Thus an error delta in the Z observations gives at worst O(delta^{1/3}) error in u and t, with constants depending on calibrated modes and theta. To pass from ordinary admittance errors to log errors requires residues bounded away from zero on the relevant compact range; very deep films can add exponential conditioning on top of this algebraic rate.

The cube-root rate cannot be improved uniformly even if one has every mode in any fixed compact lambda interval. Compare a perfectly absorbing model at t=t_0 with finite u>0 at t=t_0−2u (keep t_0>0 fixed and u small, preserve the calibrated P,Q). The linear change in log residue cancels; the resulting admittance differences are O(u³) uniformly on that interval, while both u and t have changed by order u. This is a precise local ambiguity in the infinite-absorption limit, not an inference from a vanishing numerical Jacobian.

## 4. Calibration options and their boundaries

At large lambda both unknown backings have admittance close to D, uniformly in H, by the bound in section 1. With known compact physical parameter bounds, two high modes can be used to estimate P,Q and two low calibrated modes then estimate finite H,t. For example at lambda=L and 2L, absolute admittance errors <=epsilon yield algebraic product errors O(epsilon/sqrt L) for P and O(epsilon sqrt L) for Q, in addition to O(exp(−c sqrt L)) times polynomial factors from depth. Taking sqrt L proportional to log(1/epsilon) controls that bias; this numerical error balance by itself is not an exact finite-mode uniqueness proof. At the absorbing endpoint the cube-root obstruction remains.

If the same film's backing can actually be toggled between known ideal reflecting and absorbing states without changing a,b,mu, one can instead use Y_R(lambda)Y_A(lambda)=D(lambda)^2. The two toggled readings at one mode determine both D and a, since their ratio is tanh²(D/a). A third reading with one known backing at a second mode determines its D by strict increase at fixed a, and hence P,Q. That hardware intervention is an assumption for this separate calibration protocol, not obtainable by silently treating two different films as the same coating.

## 5. Exact four-mode design on a compact prior, including infinite backing

Let P,Q and t range in compact positive intervals and allow the entire H∈[0,infinity]. Fix any two low distinct modes. For sufficiently large distinct additional modes lambda_L and lambda_H≥2lambda_L, the four exact admittances identify the full model on this prior. No upper bound on the ratio of these last two modes is needed. The following proof also explains the appropriate stability coordinate.

Near H=infinity use u=1/H and T=t+2u, as above. Compactify the whole backing range by v=1/(1+H)∈[0,1], w=v³. Take T=t+2u chi(v) where chi is smooth, equal to one near v=0 and zero away from that small neighborhood; choose the support small enough that this added shift is less than one quarter of the lower t bound. This gives uniform t>0 even on a rectangular enclosing domain in (P,Q,T,w). Near zero we have
\[
 \mathcal R(D)=e^{-DT}e^{2Du}\frac{1-Du}{1+Du},
 \qquad
 \partial_{u^3}\mathcal R=-\frac{2D^3}{3(1+Du)^2}e^{-Dt}.
\]
The derivative formula is valid for every D>0, including D u=1, because the derivative of e^{2z}(1−z)/(1+z) is −2z²e^{2z}/(1+z)². In particular the map is C¹ in w at zero (u³=w/(1−v)^3 has derivative (1−v)^-4 there and nearby); away from zero the coordinates are smooth. The calibrated low-mode determinant remains nonzero at zero: the two derivative columns of R in T,w at zero are −D e^{-Dt} and −(2/3)D³e^{-Dt}, nonproportional for distinct D. Together with the previous finite-H determinant, global two-calibrated-mode injectivity and compactness, this gives a uniform lower Lipschitz bound for the limiting map
\[
 \mathcal F_\infty:(P,Q,T,w)\mapsto (P,Q,Y_{\text{low},1},Y_{\text{low},2}).
\]
Explicitly, local lower bounds come from uniformly full-rank derivatives and uniform continuity of the Jacobian, and separated pairs use injectivity on a compact enclosing domain. The same proof remains valid at its endpoints through the one-sided derivatives.

For the actual four-mode map replace the first two coordinates P,Q by the intercept and slope of the line through (lambda_L,Y_L²),(lambda_H,Y_H²). This is mere processing of the two high observations. On that same compact domain,
\[
 Y(\lambda)^2-(P\lambda+Q)\longrightarrow0\quad\hbox{in } C^1(P,Q,T,w)
\]
as lambda tends to infinity. In the near-absorbing chart the derivative identity above bounds all backing derivatives by a polynomial in D times exp(−D t), even across a zero residual and even though the high mode need not satisfy D u<1. Outside that chart the same bound follows by differentiating the rational factor; P,Q derivatives through D add only polynomial factors. The slope/intercept coefficients remain bounded for lambda_H≥2lambda_L. Thus the actual processed map differs from F_infty by a function with derivative norm uniformly tending to zero. On the compact rectangular enclosing domain that error has a Lipschitz constant smaller than the lower bound for F_infty once lambda_L is sufficiently large. The four-mode map is therefore injective there, with a stable inverse in the (P,Q,T,w) coordinates for this fixed design. Converting back to t and reciprocal backing strength is generally only cube-root stable at perfect absorption, by the earlier sharp example.

This existence proof uses a compact prior and a two-high/two-low design; it does not give one useful threshold for all films. Measurement errors in the two high Y readings can still strongly amplify upon estimating the intercept, as just quantified. Physical high-mode access and numerical conditioning remain separate issues.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
