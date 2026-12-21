# Positive prediction: weighted few-point observations determine weak-contrast Bloch clusters to controlled order

Research draft, author-side checked. This gives a finite set of weighted correlation averages sufficient for a specified isolated wave band cluster. The weights are computed in the homogeneous reference, and the averages admit bounded estimators from ideal point-label queries without tabulating all offset tuples. Saturation, real instrument precision, sample placement cost, moderate/high contrast and global momentum coverage are not established.

## 1. Statement

On a d-dimensional unit torus, fix real Bloch momentum k not congruent to zero and let A=(-i∇+k)². Then D=A^{-1} is bounded, positive and compact. For a real periodic 0≤V≤1 and small real eta, reciprocal squared frequencies are the eigenvalues of T(eta)=D+eta D^{1/2}VD^{1/2}. Choose a positive eigenvalue a of D of multiplicity h, and an isolating circle Gamma centered at a of radius r smaller than half the spectral gap and than a/2. Write mu_j for the h eigenvalues in this cluster. Define slopes s_j=(mu_j−a)/eta at eta≠0.

For b=1,…,h the centered cluster moment has expansion M_b(eta)=Σ_j(mu_j−a)^b=Σ_{m≥b}c_{b,m} eta^m. Each c_{b,m} integrates the length-m phase correlation
\[
 C_m(y_2,\ldots,y_m)=\int V(x)V(x+y_2)\cdots V(x+y_m)\,dx
\]
against an explicit reference-only finite signed coefficient measure. All Fourier modes and discontinuous binary labels are allowed. For any fixed L≥h, if two specimens have sup-offset errors at most δ in C_m for m≤L, then
\[
 \left|\sum s_{j,A}^b-\sum s_{j,B}^b\right|
 \le C_{b,L}\bigl(\delta+\eta^{L+1-b}\bigr)
\]
for all sufficiently small positive eta. Constants depend on the reference, cluster proximity and truncation order. The data requirement can equivalently be replaced by bounds on the finitely many coefficient averages actually used, not on the entire word tables. Noiseless exact matching gives δ=0.

## 2. Kernel weights, with a smooth anchor

Set R(z)=(z−D)^{-1} and C=D^{1/2}VD^{1/2}. Expand the Riesz contour and resolvent. The formal coefficient of eta^m is the contour integral of
\[
 (z-a)^b \operatorname{tr}[R(z)(C R(z))^m]\,{dz\over2\pi i}.
\]
A naked unregularized trace need not be trace class; the following marked representation gives its meaning. Cyclically move D^{1/2} past R, putting m−1 copies of K=D R and one H=D R² between the m V factors. Compare this product to the all-complement product (each kernel restricted to Q=I−P, with P the eigenspace projection). Its contour integral is zero by analyticity inside Gamma. The telescoping difference of the products is a sum of m cyclic terms with one designated smooth factor KP or HP and the other factors either full or complementary. KP and HP have finite Fourier support.

K, H and their complementary versions have uniformly L¹ convolution kernels on Gamma, in any fixed dimension. The periodic Bloch heat kernel has absolute integral at most one at small time, by the Gaussian lattice-image formula with unit-modulus phases. At large time its absolutely convergent Fourier series decays exponentially since k is not reciprocal. Integration gives an L¹ kernel for D. For K, split off finitely many modes until the remaining values of D are less than half the minimum of |z|, and expand on the high modes in powers of D_high/z. Each finite initial power has L¹ kernel by convolution; beyond p>d/2 use the finite absolute Fourier sum of D_high^p and a geometric tail. H=z^{-1}(K+K²) has the same property.

Put the marked smooth kernel on the closing edge of its cycle. Choose the preceding m−1 edge displacements freely and integrate the initial vertex uniformly. The material factor is C_m at the accumulated offsets; the absolute integral of the cycle weight is at most the supremum of the smooth factor times the product of the other L¹ norms. This proves the finite-measure claim, including m=1 where the marked factor is evaluated at zero displacement. The contour conjugation symmetry makes c_{b,m} real.

For rigor first replace C by D^{1/2}e^{-tA}Ve^{-tA}D^{1/2}, t>0. The contour coefficients are trace-class and the natural kernels above are filtered by e^{-2tA}. Their L¹ kernels converge in L¹ as t→0 by the Bloch heat approximate identity, and the marked kernels converge uniformly. The absolute anchored bounds prove convergence of every marked integral. Meanwhile T_t→T in operator norm by compactness of D^{1/2}, uniformly on compact eta sets. The Riesz moments converge there in trace since the difference of their finite-rank contour operators has rank at most 2h. Their Taylor coefficients converge, establishing the full-operator formula.

## 3. From these averages to a forecast

For complex eta on a sufficiently small fixed circle the Riesz rank remains h, and the spectrum in the cluster lies in |mu−a|≤|eta| ||D|| by the resolvent bound for the normal base operator. The contour trace is the sum of powers even with a Jordan block. Thus M_b=O(|eta|^b); the analytic expansion starts at m=b and Cauchy estimates bound its remainder after L uniformly by O(|eta|^{L+1}). Divide by eta^b. Each of the finitely many coefficient errors is linear in δ by the kernel bound, yielding the stated slope moment estimate.

By Newton identities, the first h slope moments give a monic polynomial on a bounded set of roots and its coefficients are Lipschitz in the moments. Thus the polynomials of two specimens differ coefficientwise by O(δ+eta^{L+1-h}). Their sorted real roots differ by O((δ+eta^{L+1-h})^{1/h}). For example, surround the roots of the reference polynomial by disks of radius a sufficiently large constant times this scale. On outer boundaries the product form and coefficient bound give strict Rouché inequalities; each component preserves its root count and contains at most h disk diameters. This gives matching in real sorted order. If the limiting slopes are separated into groups of multiplicity at most r_0, the same argument within each group uses the lower bound on all other factors and replaces 1/h by 1/r_0 at sufficiently small contrast and error (take δ small enough compared to the group separation). In particular, if the common limiting slopes are simple, the corresponding squared frequencies differ by O(eta δ+eta^{L+2-h}); without simplicity the sufficient estimate is O(eta(δ+eta^{L+1-h})^{1/h}). Reciprocals are stable here since the cluster is bounded away from zero. These are sufficient bounds, not claimed minimax rates.

Given noisy slope moments, one may minimize the moment discrepancy over ordered bounded real slope tuples (compact finite-dimensional optimization) instead of assuming a noisy monic polynomial has real roots. The true tuple is feasible within the stated moment error, so the optimizer differs from its moments by at most twice that error. The same ordered-root estimate applies.

## 4. Ideal point acquisition

For each coefficient sample a uniform contour angle and a uniform marked term among the m telescoping terms. Sample the m−1 nonclosing displacements independently with densities proportional to the corresponding absolute kernel values, multiplying by each L¹ norm and unit complex phase to compensate. If a density has norm zero the term is zero. Start at a uniformly sampled vertex and query V at the m accumulated positions. Multiply the labels, evaluate the marked kernel at the closing displacement and apply the known contour and m-term factors. The real part is a bounded unbiased coefficient estimator. The reference weights are independent of the unknown specimen; exact sampling from them is part of this idealized model. A numerical sampler needs its own bias error bound.

If labels flip independently and freshly at known probability p<1/2, replace each Y by (Y−p)/(1−2p). Conditional on locations the product is still unbiased and has absolute bound inflated at most (1−2p)^{-m}. This does not cover unknown p, positioning errors, persistent flip fields or correlated readout. For fixed coefficient list, independent averages give root-mean-square precision epsilon with O(epsilon^-2) trials per coefficient, with constants depending on the order, reference and flip probability. No additional small-contrast power is needed to reach a fixed **slope moment** precision, since every coefficient used for the bth slope moment has m≥b and hence weight eta^{m−b}. The claims concern point reads, not PDE solve costs, discretization or physical instruments.

## Checks and relation to examples

The exact finite section checker verifies low-order matches and the first cubic centered trace difference for a binary four-by-four catalog. It evaluates cycle residues without any numerical eigenvalue calculation; the continuum operator claim is provided by the analytic convergence argument, not by that finite fixture. See the explicit [corner counterexamples](../ct-equal-deck-bloch-splitting/README.md) and the distinct [normal-incidence true stop-band counterexample](../ct-three-deck-normal-incidence-stopband/README.md). Contour moment perturbation is classical. The proposed increment is its combination with bounded, targeted optical/acoustic phase observations in this specific weak-contrast model; no priority or publication rank is claimed.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
