# Two-face film reads distinguish depth, but relative transmission precision is not absolute precision

Research draft, author-side checked. When both faces of a strongly reacting film are accessible, the difference of two log self-admittance changes locates a buried reactive interval, while the log through-channel change measures its integrated extra reaction with only algebraic sensitivity to large background reaction. Together they give an explicit approximate depth, width and amplitude inverse under **relative accuracy on the changes**. The absolute through signal is still exponentially small. This is a two-port model (both faces driven and observed), not a contradiction to [one-sided exponential screening](../ct-film-two-layer-depth-screening/README.md), a claim about relative error in a real instrument, or a cross-reaction experimental result.

## Two-port identity

On t∈[0,1] use −a v''+q(t)v=0 with constant known a>0. Impose values independently at the two ends and measure outward flux; Y is the real symmetric two-by-two Dirichlet-to-Neumann matrix. Let T=−Y_{01}>0 be the magnitude of the through entry. For the left fundamental solution S with S(0)=0, a S'(0)=1, one has T=1/S(1). For a perturbation q_theta=q_0+theta eta 1_[d,d+ell] (theta∈[0,1]) differentiation gives
\[
 \frac{d}{d\theta}\log (1/T_\theta)
 =\eta\int_d^{d+\ell}G_\theta(x,x)\,dx ,
\]
where G_theta is the zero-both-ends Green function. To see this, use the right zero-value, unit-inward-flux fundamental solution V. Green's identity for the perturbed S gives derivative of S(1) equal to \(\int \eta 1_{[d,d+\ell]} S V\), while the diagonal Green function is S V/S(1). Likewise each self-entry difference \(\Delta_i=Y_{ii,1}-Y_{ii,0}\) is the integral of the nonnegative reaction difference times the i-boundary normalized solution in each medium. All three increments used here are strictly positive when written as Delta_0, Delta_1 and log(T_0/T_1).

## Thick-screening asymptotics and what can be recovered

Assume q_theta∈[A²,A²+B] with fixed B and large A. Let k=A/sqrt(a), and suppose [d,d+ell] stays a fixed distance from both ends, ell stays positively bounded below, and eta lies in a fixed positive bounded range. Comparison with the two constant extreme reaction coefficients gives, uniformly in this class,
\[
 \Delta_0=\frac{\eta}{2k}e^{-2kd}(1+O(A^{-1})),\qquad
 \Delta_1=\frac{\eta}{2k}e^{-2k(1-d-\ell)}(1+O(A^{-1})).
\]
For example the left comparison solution is sinh(k(1−x))/sinh(k), hence e^{-kx} times an exponentially small relative correction away from the right end. The upper and lower comparison exponents differ by O(A^-1), and the finite integration-end factor \(1-e^{-2k\ell}\) is exponentially close to one. The right side is symmetric. The two-sided Dirichlet Green diagonal for constant q is \(\sinh(kx)\sinh(k(1-x))/(a k\sinh k)\). By positive Green-kernel comparison with the extreme coefficients, it is \((2a k)^{-1}(1+O(A^{-2}))\) away from boundaries, uniformly for q_theta. Hence
\[
 M_\text{read}=2a k \log(T_0/T_1)=\eta\ell(1+O(A^{-2})).
\]
The through-channel samples the integrated increment at this order independently of its depth. Its **absolute** change is T_0 times its small fractional change, with \(T_0\asymp a k e^{-k}\); no relative-channel identity removes this small amplitude.

Put
\[
 \widehat m=\tfrac12-(4k)^{-1}\log(\Delta_0/\Delta_1),\qquad
 Z=\log\bigl(2k\sqrt{\Delta_0\Delta_1}/M_\text{read}\bigr).
\]
These satisfy \(\widehat m=d+\ell/2+O(A^{-2})\) and \(Z=k(\ell-1)-\log\ell+O(A^{-1})\). The latter scalar function is strictly increasing with derivative at least k/2 on the declared fixed width interval for sufficiently large A; invert it there (clip at endpoints when appropriate) to estimate ell. With eta estimated by M_read divided by this width, midpoint and width errors are O(A^-2), and amplitude relative error is O(A^-2). If each **increment** Delta_0, Delta_1, log(T_0/T_1) is measured to relative error at most nu<1/2, their logs carry additive O(nu), giving midpoint/width errors O(A^-2+nu/A) and relative amplitude error O(A^-2+nu). Depth of the interval's first face follows by subtracting half the width.

These are precisions in the *baseline differences*, not in the raw diagonal outputs or raw through entry. In particular the raw through precision needed to read its log increment can be exponentially small in A. A hardware comparison should report that separate absolute signal requirement and the availability of access to both faces.

## Exact finite fixture

Take a=1, baseline q=400, and increase q by one on [0.7,0.85]. The exact phase-core transfer checker encloses the front self-admittance change in (1.7e-14,1.8e-14), the back self-admittance change in (6.1e-5,6.3e-5), and the through-channel fractional change in (.0037,.0038). The **absolute** through change is only (3.0e-10,3.2e-10). This explicitly distinguishes the algebraic relative gain from the absolute signal loss. Layer transfers and exponentials are outward enclosed using rational arithmetic. The calculation is a normalized diffusion/reaction model and tests no particular device or sample.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
