# Thin-coating identifiability does not prevent an exact loss of information

Author-side checked theory and synthetic arithmetic, not independently reviewed or tested in an instrument. Use the [calibrated passive coating model](../chemoelastic-coating-three-support-inverse/README.md). The known-core, fixed positive Laplace-frequency signal is the rescaled chemical difference Y=B S/(a+S); assume independent additive Gaussian noise of known fixed standard deviation σ in this same scalar channel, not a model of low-frequency acquisition cost, real voltage precision, or contact drift.

For known a,B,R>0 and fixed 0<m<M, both unknown coating moduli d=3K_s,g=4G_s lie in [m,M]. Thickness is h=(b−R)/R. Consider families t=h/h₀∈[1,2] for small known h₀>0; constants may depend on these prior bounds and known core. For fixed moderate distinct spring settings k₀,k₁,k₂≥0, all three parameters (t,d,g) are recoverable to small error ε at constant confidence using O(1+σ²/(ε²h₀²)) repetitions in total. Conversely, even if h is known and adaptive queries allow completely unlimited k≥0, estimating one modulus to error ε uniformly requires Ω(σ²/(ε²h₀²)) samples at constant confidence, for sufficiently small positive ε and a nontrivial modulus range. Thus physically upping exterior clamp strength cannot correct this loss in the stipulated chemical readout.

## Lower bound, uniform over all clamp strengths

Let u=1−(1+h)^−3, s=kb, and A(s)=d(g−s)/(d+g), J(s)=(s−g)/(d+g). Exact algebra from the coating formula gives

    Y/B = (s+u A)/(a+s+u(A+aJ)).

Both A,J and their modulus derivatives are bounded by C(1+s) on the compact positive prior. For small u the denominator is bounded below by c(1+s) for every s≥0. Quotient differentiation yields |∂dY|+|∂gY|≤C′u≤C″h. At the *same* h, choose two interior d values at distance 3ε and common g. For any adaptively chosen k, condition on the prior transcript and query choice; the two conditionally normal defaults have the same variance and squared mean separation ≤C h₀²ε². The KL chain rule gives total divergence ≤NC h₀²ε²/σ². An estimator accurate to ε with probability at least 3/4 on both alternatives induces a test with total variation ≥1/2; Pinsker gives the asserted necessary N. No bound was imposed on k, and the test uses only this terminal chemical channel.

## Matching upper bound with three moderate calibrated settings

Write s₀=kR. Expanding the exact formula for S uniformly in C¹ on a compact t,d,g box at each fixed k yields

    (S(k)−s₀)/h₀ = A₀+A₁ s₀−A₂ s₀²+O(h₀) in C¹,
    A₀=3t dg/(d+g), A₁=t[1+3(g−d)/(d+g)], A₂=3t/(d+g).

For clarity in the derivative remainder, substitute h=h₀t, u=3h+O(h²), s=(1+h)s₀ into S=(s+uA)/(1+uJ); the first-order coefficient before substituting s₀ is s₀+3(A−s₀J)=s₀+3(d+s₀)(g−s₀)/(d+g). Quotient Taylor remainders are uniform with one t,d,g derivative because the denominator is smooth and stays positive. Distinct s₀ make the coefficient-to-readout matrix nonsingular. The leading inverse is explicit:

    t=[−A₁+sqrt(9A₁²+32A₀A₂)]/8,
    d+g=3t/A₂,  (g−d)/(d+g)=(A₁/t−1)/3.

On a box containing the admissible coefficient range, A₀,A₂ have positive lower bounds and A₁ is bounded; the inverse is uniformly Lipschitz there. The exact normalized forward map remains uniformly lower Lipschitz for small h₀: the O(h₀) derivative perturbation estimates differences along the convex parameter box, not just absolute residuals. For these bounded k, the conversion Y↔S is uniformly bi-Lipschitz on the compact response range. It follows that the raw readout vector separates parameters by at least c h₀ times their distance. Average independently repeated readouts at each of the three settings, and fit the closest vector from the exact compact model. Coordinate-average errors O(εh₀) imply the stated accuracy; Gaussian tails yield the claimed sampling dependence for fixed confidence.

Run python3 check.py and compare with replay.txt. The checker tests the leading inversion exactly and demonstrates uniform absolute h-scale differences for spring settings greater than 10⁶ as well as small ones. This is a fixed-prior spectral sampling result, not a claim that ordinary terminal measurements isolate the needed inverse or that increasing actual time or range cannot help in other noise channels.
