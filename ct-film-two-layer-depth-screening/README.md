# Two-layer reaction calibration: two exact modes suffice, but depth is exponentially screened

Research draft, author-side checked. When a film has one known internal interface and unknown **two constant reaction levels**, two distinct exact static mode reads identify the levels globally, with a Lipschitz inverse on compact allowed positive ranges. This does not contradict [finite-data blindness for arbitrary profiles](../ct-film-discrete-depth-identification/README.md). It also does not mean the reads are useful under noise: a one-signed reaction change confined to depth d is exponentially screened in a strongly reacting coating, and higher static modes or positive-real Laplace frequencies cannot improve its maximum signal. We prove this with an exact bounded-error lower bound; no claim is made about unmodeled film morphology or reactive concentrations inferred from an actual measurement.

## Two layers with a fixed interface

On t∈[0,1], use known smooth positive a(t), b(t), known Robin H>=0 or the ideal absorbing back, and static normal equation
\[
 -(a v')'+(\mu(t)+\lambda b(t))v=0,\qquad v(0)=1.
\]
The unknown positive mu is constant on each of two fixed depth intervals I_1=(0,d), I_2=(d,1), with d known in (0,1). Let \(Y_\mu(\lambda)=-a(0)v'(0)\). For two candidates A,B, the Green identity gives exactly
\[
 Y_A(\lambda)-Y_B(\lambda)
 =\int_0^1(\mu_A-\mu_B)\,v_{A,\lambda}v_{B,\lambda}\,dt .
\]
All interior solutions are strictly positive (including for ideal zero value at the back).

For a fixed coefficient profile and λ₂>λ₁ denote the two solutions v₂,v₁. Their unequal-mode Wronskian \(W=a(v_2'v_1-v_2 v_1')\) satisfies \(W'=(\lambda_2-\lambda_1)b v_1v_2>0\) and W(1)=0 by the same terminal condition, including Dirichlet. Hence v₂/v₁ is strictly decreasing with depth. Apply this separately to A and B. The ratio of positive weights \((v_{A,2}v_{B,2})/(v_{A,1}v_{B,1})\) strictly decreases with t. Therefore, setting M_{ji}=integral_{I_i} v_{A,j}v_{B,j}, we have \(M_{21}/M_{11}>M_{22}/M_{12}\), so M is nonsingular. The two data differences are M times the two reaction-level differences, proving global uniqueness. On a compact positive coefficient box the strict determinant gap and the bounded entries are uniform by continuity in the two independent candidate profiles, so the inverse is Lipschitz there. A single mode cannot generally suffice, because both reaction-level derivatives are strictly positive energy weights and its level curve through an interior positive tuple is nontrivial.

The proof does not recover an unknown interface depth, nor claim a determinant of this sign for three or more unknown layers. This is a two-distinct-mode theorem with layer geometry and transport known.

## Quantitative masking of a deep change

For a transparent explicit bound take constant a>0, b,c>0, reflecting back, and allow positive-real Laplace s to enter as +cs. Let two reaction profiles lie between A² and A²+B_0 for A large and fixed B_0, and let their difference be a fixed positive increment eta on [d,d+ell] and zero elsewhere, with 0<d<d+ell<=1. Raising lambda or s with the same material reduces the normalized solution v pointwise by the comparison principle for the positive one-dimensional operator. The Green identity above with nonnegative increment then shows
\[
 \sup_{\lambda,s\ge0}|Y_A(\lambda,s)-Y_B(\lambda,s)|=Y_A(0,0)-Y_B(0,0)
\]
where A denotes the larger reaction profile in this formula. This is a fixed-change detection statement, not a claim that DC distinguishes two arbitrary unknown independently adjustable layers.

Write \(k_l=A/\sqrt a\) and \(k_h=\sqrt{A^2+B_0}/\sqrt a\). Constant reaction comparisons at DC bound each candidate solution between the reflecting hyperbolic profiles at these two rates. Such a profile lies between \(\tfrac12 e^{-kt}\) and \(2e^{-kt}\) for t∈[0,1]. Thus the all-mode signal lies between
\[
 \frac{\eta}{8k_h}e^{-2k_h d}(1-e^{-2k_h\ell})
 \quad\hbox{and}\quad
 \frac{2\eta}{k_l}e^{-2k_l d}.
\]
In particular its logarithm divided by A tends to −2d/sqrt a, at fixed d,ell and increment. Under adversarial additive errors of at least half the upper signal, every read can give identical midpoint responses for the two films. This applies to any adaptive schedule restricted to those lambda,s, even unlimited reads, since there is a uniform bound on the entire allowed admittance surface. Independent statistical noise that can be averaged is a different model.

The exact rational fixture uses a=b=1, d=.7, baseline reaction 400, and a unit increment only in the deep layer. At DC the difference is in (1.7e-14,1.8e-14) and at static lambda=9 in (1.2e-14,1.3e-14). The enormous conditioning loss occurs despite exact uniqueness and the low-dimensional correct model. These are dimensionless values, not feature sizes or resolution numbers of a particular instrument.

The proof uses classical comparison and a two-function Chebyshev argument for actual modal weights. The checker encloses the finite transfer examples using only directed rational interval arithmetic on the elementary layer formulas.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
