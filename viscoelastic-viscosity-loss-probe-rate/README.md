# Optimal loss-only frequency probe rate for viscosity

Author self-check; civilian material metrology model, no experiment, peer review, priority, or device-cost claim. The earlier [exact readings note](../viscoelastic-single-channel-thresholds/README.md) targets full finite spectral recovery; [viscosity moment brackets](../viscoelastic-viscosity-moment-brackets/README.md) target prediction from fixed exact complex data. Here the spectrum may have arbitrarily many modes, inference uses **loss only**, and frequencies may be chosen depending on tolerance.

Let μ be any probability law on known 0<a<b with support [a,b]. A query at any angular frequency ω>0 returns the loss L_μ(ω)=∫ωr/(r²+ω²)dμ up to bounded additive error ε in normalized modulus units, no stochastic independence assumed. The target F_μ=∫1/r dμ is the zero-frequency loss slope (relaxing viscosity), not the rate distribution. For n≥1 fixed, the worst-case error optimized over deterministic procedures using at most n queries is of order **ε^(2n/(2n+1))**, as ε→0, with constants depending on a,b,n. The lower bound permits deterministic adaptive frequencies and repeated points. Upper uses a fixed n-node geometric scaling and weights derived before observing data. A lower hardware frequency bound, unknown additive drift, random-noise replication, or using storage jointly is a different problem.

## Upper: remove the first n−1 frequency biases

Set y=ω² and Q_μ(y)=L_μ(sqrt(y))/sqrt(y)=∫r/(r²+y)dμ. Evaluate at n nodes y_j=c_j² h² with fixed distinct c_j>0 and scale h. For each r, the Lagrange interpolant of r/(r²+y) at these nodes, evaluated at y=0, is below 1/r by exactly

    product_j y_j / (r product_j(r²+y_j)).

For example, after subtracting the interpolation polynomial and multiplying by r²+y, the error numerator has the n specified roots; evaluating at y=−r² fixes its coefficient. Thus the bias is at most C h^(2n). Lagrange weights at zero depend only on node ratios, and perturbations of values Q are at most ε/(c_j h), giving error ≤C h^(2n)+C' ε/h. Pick h proportional to ε^(1/(2n+1)) (with constants in the chosen rate units).

## Lower: one adversary for any deterministic query schedule

Fix 2n+3 distinct rates r_i strictly inside [a,b], and a reference probability μ0 assigning each equal positive mass. Supply a deterministic adaptive algorithm the exact reference responses and record the finitely many queried frequencies (if early stopping, record only those it used). Let h≤1 be chosen below, m≤n the number of queried nodes ω≥h, counting multiplicity harmlessly. Define

    P(y)=product_{ω_j≥h} (y−ω_j²)/(1+ω_j²),
    D(y)=product_i (y+r_i²),
    R(y)=P(y)(1+A y P(y))/D(y).

Choose A so ∫_0^∞ R(y) dy/sqrt(y)=0, i.e. minus the weighted integral of P/D divided by the weighted integral of yP²/D. Both integrals converge, and A is uniformly bounded over all queried frequencies. In fact each linear factor has bounded coefficients and value −1 at y=−1, with limiting polynomials as the node tends to infinity. The compact set of possible P (over m≤n) contains no zero polynomial, so ∫_[1,2] yP²/D dy/sqrt(y) has a positive minimum. Numerator integral has finite uniformly bounded majorant since deg P≤n. The rates are fixed, degree numerator ≤2n+1<deg D, and all poles are simple. Thus R(y)=sum_i t_i r_i/(y+r_i²) with signed t_i uniformly bounded by the residue formula. The integral constraint gives sum_i t_i=0 exactly, using ∫ y^(-1/2)/(y+r_i²)dy=π/r_i. Therefore t_i are a permissible signed perturbation of μ0 after a small uniform scaling.

By construction all ω≥h queries have R(ω²)=0. On 0≤y≤h² each factor of P in absolute value is at most its absolute value at zero. Thus |R(y)|≤C |P(0)| there. Also |P(0)|≥(h²/(1+h²))^m≥2^(−n) h^(2n). Scale the signed masses by λ=c h^(2n)/|P(0)| for a small fixed c>0, and form μ±=μ0±(λ/2)sum_i t_i δ_(r_i). Both are probabilities on the fixed window because λ and the t_i are uniformly bounded and c can be made small. Their viscosity gap is λ |R(0)| = c h^(2n)/D(0). At low queried ω, each response differs from the reference by at most C'' h^(2n+1), and at high queried ω it equals the reference. Set h a sufficiently small constant times ε^(1/(2n+1)), so both worlds admit the same recorded transcript under the stipulated per-reading error. This also validates adaptive selection inductively, since every prefix is shared. At least one viscosity estimate must err by half the gap. The proof does not rely on physical repeated noise or private random bits.

## Boundaries

Frequency and rate units may be rescaled before forming P; fixed a,b are essential to the stated constants. The rate result does not reconstruct all Maxwell times, does not address broad spectra with arbitrarily slow rates, and does not prescribe a practical frequency band when the device has lower and upper limits. For a primary materials account of the underlying identification challenge see [Jalocha–Constantinescu–Neviere](https://doi.org/10.1016/j.ijsolstr.2015.04.018). Run `python3 check.py | cmp - replay.txt` for exact rational interpolation and signed-adversary checks.
