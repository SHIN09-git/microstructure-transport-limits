# Paired oriented and total scans calibrate an unknown AT2 length, at a sharp noise rate

Research note, author checked, not peer reviewed. The setting is the registered periodic one-dimensional damage-only AT2 functional and its two half-line impedances, not full elastic fracture. Unlike the [second-scale experiment](../unknown-length-pinned-crack-calibration/README.md), this protocol uses the **same unknown length** for both readouts: the total pinned scan E and the left oriented impedance z_L. Equivalently the data are E and d=2(z_L−E)=z_L−z_R. Both curves are observed throughout the period with deterministic absolute errors bounded by δ (changing to the equivalent data adjusts that bound by a fixed constant).

For coefficients in a positive bounded β-Hölder class, 0<β≤1, and unknown λ restricted to a compact positive interval, the exact paired curves identify λ and the registered coefficient whenever the coefficient is nonconstant. At constants the parameter λ is unidentifiable. On a uniformly nondegenerate subclass (a fixed subinterval where |d|≥d_*>0), the optimal worst-case error for estimating **λ** from the full noisy curves has order
```
δ^(2β/(β+1)).
```
The lower holds for nondegenerate classes with a smooth nonconstant interior coefficient-and-length instance satisfying the margin strictly. This stated exponent concerns calibration of λ, not reconstruction of the fine-scale coefficient. It assumes ideal spatial access to oriented information, not a repeatable laboratory instrument.

## 1. A local weak formula for the parameter

Write ζ=λa and S=2E²+d²/2. The two Riccati equations give
```
f=(log E)'=−d/ζ,    d'=2ζ/λ²−S/ζ.
```
Because E and z_L are uniformly positive bounded and a is uniformly C^β, the pair g=log E and d is uniformly C^{1,β}. Away from d=0, eliminate ζ to obtain
```
λ^(−2)= −g'd'/(2d) + S (g')²/(2d²),
S=2 exp(2g)+d²/2.
```
The right-hand side is pointwise in the exact data. If d vanishes identically, E is constant and both Riccati equations with z_L=z_R imply a=E is constant; conversely constant a gives both constant readouts. Otherwise some open interval has d nonzero and determines λ, then the oriented inverse recovers a. There is no use of derivatives of noisy observations in the estimator below.

## 2. Better calibration stability than estimating the two slopes separately

Fix an interior interval with the common nondegeneracy promise and a nonnegative smooth weight φ of mass one compactly supported in it. Let F(g,d) be the integral of the displayed right-hand side against φ. For any two feasible coefficient-and-length models agreeing with the same noisy input, both components of u=(g_1−g_2,d_1−d_2) have sup norm ≤Cδ (use the positivity margin, and compare exact curves). A uniform C^{1,β} bound and length-r secants imply
```
∥u'∥∞ ≤ C δ^(β/(β+1)),
```
by choosing r comparable to δ^(1/(β+1)). When δ is small enough, every convex interpolation of the values of d remains separated from zero on the support, since the two exact d's are uniformly δ-close. Taylor-expanding the smooth integrand around model 2, its value-difference terms cost O(δ); the quadratic remainder is O(δ^(2β/(β+1))). The linear derivative terms are integrals of form ∫B u_j', where B has compact support and a uniform C^β bound (φ is already included). For a smooth convolution at scale r,
```
∥B−B_r∥∞≤C r^β,   ∥B_r'∥_1≤C r^(β−1).
```
These follow from the uniform modulus and zero mean of the derivative kernel; convolution is on the physical period. The unsmoothed remainder times u' costs O(r^β δ^(β/(β+1))); integrate the smooth term by parts against u to bound it by O(δ r^(β−1)). Both are of order δ^(2β/(β+1)). This yields the stated upper bound for λ^(−2), and also λ on the supplied positive compact interval. Selecting any exact feasible model gives a nonconstructive estimator with this accuracy; true model supplies existence. For larger δ use the parameter diameter. A pointwise plug-in slope estimate only certifies the weaker exponent β/(β+1).

## 3. A joint exact-model oscillation hides a larger length shift

Fix smooth positive nonconstant a_0 strictly inside the class and fixed interior λ_0. Let h=1/N, ε=c h^β with a sufficiently small fixed c, and t_N(x)=1+ε cos(2π N x). Put H=mean_per_cell(1/t_N), and define
```
λ_N=λ_0 sqrt(H),    a_N(x)=a_0(x) sqrt(H) t_N(x).
```
All are in the a priori class for c small and N large; their length displacement is comparable to ε² since
```
H−1 = mean[(ε cos(2π N x))²/(1+ε cos(2π N x))]
```
by zero mean of the cosine. The `(u, λ a u')` transfer system has off-diagonal entries 1/(λ a) and a/λ. For model N these are respectively
```
[1/(λ_0 a_0(x))] [1/(H t_N(x))],
[a_0(x)/λ_0] t_N(x).
```
The bracketed factors (and t_N) each have mean one on a microscopic period; minus one they are O(ε) with globally bounded periodic primitives O(ε h). Multiplication by the smooth background entries preserves the O(ε h) primitive bound on every interval of length at most one, by integration by parts. Transfer matrices over any length at most one differ uniformly by O(ε h): in Duhamel's identity for their difference, integrate the matrix coefficient difference once by parts, using the small primitive, bounded fundamental matrices and uniformly bounded derivatives with respect to the intermediate endpoint. The period-one transfers for both models are uniformly hyperbolic near the fixed reference: off-diagonal entries positive, determinant one, trace uniformly above two by positivity and compactness (or uniform bounds on a and λ). Their normalized growing and decaying eigenvectors, hence z_L and z_R, are locally Lipschitz functions of the matrix entries, uniformly over pin positions. Therefore the exact paired curves differ in sup norm by at most C ε h.

Choose the fixed detection subinterval where the base |d| strictly exceeds the admitted margin; the same holds for model N when h is small because its readout is uniformly close. Give identical midpoint readouts for the two models at error budget δ, taking h comparable to a small constant times δ^(1/(β+1)) via an integer N. Their λ separation is ≳ h^(2β), giving the matching calibration lower bound. This hides a change of λ in a matched pair of *dynamical coefficients*, not by an unknown translation of the scan.

## Replay

Run `python3 check.py | cmp - replay.txt`. The finite rational checks verify the weak-calibration algebra, mean-matching construction on rational cell values, and exponent identities. The transfer statement is the analytic small-primitive estimate, not an experiment. No Gaussian calibration theorem or finite-query sampling lower is asserted.
