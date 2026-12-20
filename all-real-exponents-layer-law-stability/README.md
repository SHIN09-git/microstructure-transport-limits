# The fixed-exponent logarithmic rate holds for every real p≠2

Research note, author checked, not peer reviewed. This removes the rationality restriction in the [small mixed-stress inversion theorem](../fixed-exponent-layer-law-stability/README.md). The same fixed-stress observation model, known p and coefficient interval, completeness of the strain readout, and deterministic adaptive lower bounds apply. There is no uniform bound as p→2 or claim of instrument precision.

**Result.** For every fixed real p>1, p≠2, the optimum deterministic worst-case W_1 error for n point reads of the normal strain on a sufficiently small supplied normalized stress interval, each with absolute adversarial error ≤δ, remains
```
Θ( n^(−1)+[log(1/δ)]^(−1) ).
```
As before the logarithmic term is zero if δ=0, and the constants depend on the fixed p, a priori range and aperture. The companion's lower bounds did not use the rationality restriction (analytic moment cancellation and query count), so only the upper bound is new.

## 1. The reliable Taylor coefficient indices miss no adjacent pair

The companion formula uses c_k=(2k+1)^(−1) binom(α(2k+1), k), α=(2−p)/2. For 1<p<2 let d=dist(2α,Z)/3>0, and call k reliable if dist(α(2k+1),Z)≥d. If two adjacent indices were both unreliable, subtraction would give dist(2α,Z)<2d, a contradiction. The same falling-product estimate as in the rational case gives |c_k|≥exp(−C_p(k+1)) at reliable indices, independently of how close other coefficients come to zero. For p>2 every index can be used by the bound in the companion. Reliable indices are known from the specified exponent.

The finite Chebyshev sampling calculation in the companion proves, for two feasible laws on z=1/a, that on a degree-N Taylor cutoff their reliable moments differ by ≤C exp(Ck)(3/16)^N at 2k+1≤N. Normalize y=(z/u)^2, where u is the upper endpoint for z, and let ν be the pushforward of z times the law of z. It is supported in [a,1] with a=(l/u)^2>0. Dividing by u^(2k) converts the reliable moment estimates to moments in the y variable, absorbed by exp(Ck).

## 2. A quantitative polynomial lemma for the reliable powers

Let S⊂nonnegative integers omit no adjacent pair. For any fixed a∈(0,1) and any ψ on [a,1] with uniformly bounded supremum and Lipschitz constant, there is, for each n, an ordinary polynomial Q_n supported only on powers indexed by S∩[0,n] such that
```
sup_[a,1] |ψ−Q_n|≤C_a/n,
sum |power coefficients of Q_n|≤ exp(C_a(n+1)).
```
Here only bounded tests are needed; constants can be multiplied by the input norm. The proof below does not assume a periodic pattern of omissions.

First set L=floor(τ n) with a sufficiently small fixed τ>0, eventually taking L≥1. Let P_L be an ordinary degree-L Jackson approximation on [a,1] as in the companion, error C/L and coefficient sum ≤exp(C_a L). To move all its powers above L, multiply by
```
F_L(y)= y^L ∑_(j=0)^B binom(L+j−1,j) (1−y)^j,
B=ceil(C_a L).
```
On [a,1] this is at most one and within exp(−L) of one when C_a is sufficiently large. Indeed the infinite binomial sum gives one, and the tail is at most t^(−B)[y/(1−t(1−y))]^L for fixed t>1 with t(1−a)<1; the bracket is uniformly bounded. Its power coefficient sum is at most exp(C'_a L), using binom(L+j−1,j) ≤2^(L+j) and the coefficient sum 2^j for (1−y)^j. Consequently G_L=P_L F_L approximates ψ with error C/L, has all powers k in [L,D_a L], and its coefficient sum is ≤exp(B_a L) for fixed B_a,D_a.

Now L²-project every monomial y^k in G_L onto V=span{y^λ:λ∈S∩[0,n]} in L²[0,1]. If k∈S the error is zero. Otherwise the exact distance is
```
dist(y^k,V) = (2k+1)^(−1/2) ∏_(λ∈S∩[0,n]) |k−λ|/(k+λ+1).
```
Indeed the squared distance is the augmented Gram determinant divided by the original one, and each Gram entry is 1/(λ+μ+1); the elementary Cauchy determinant identity gives the formula. Restrict to integers λ≥2D_a L in the product; the factor there is ≤exp(−k/λ). Since at least one in each pair belongs to S, the sum of reciprocal reliable λ in [2D_a L,n] is bounded below by c log(n/(2D_a L))−C. By choosing τ small (depending on a only), this lower bound can be made greater than B_a+3, uniformly for large n. Since k≥L, the L² projection error of G_L is at most e^(−3L). The discrepancy is an ordinary polynomial of degree ≤n (choose D_a τ<1); expanding it in the shifted orthonormal Legendre polynomials gives sup_[0,1] ≤(n+1) times its L² norm, by the standard Legendre bound |P_j|≤1 on [−1,1]. Thus its uniform projection error on [a,1] is ≤C_a/n. Finally the projection's L² norm is ≤∥G_L∥_2≤exp(B_a L), hence its sup on [0,1] is ≤(n+1)exp(B_a L). Ordinary Chebyshev expansion (or its recurrence as in the companion, with the affine map from [0,1]) gives the claimed exp(C_a(n+1)) bound on its power coefficient sum. Bounded small n is absorbed in C_a. This proves the lemma.

## 3. Transfer to the noisy inverse

For dual W_1 tests φ in z with Lipschitz constant one and φ(l)=0, take ψ(y)=φ(u√y)/(u√y), uniformly bounded and Lipschitz on [a,1]. Use the lemma with n_0=floor(cN) for a sufficiently small fixed c, so 2n_0+1≤N. The approximation error for testing the two tilted measures is O(1/n_0), and testing the reliable polynomial costs at most exp(C(n_0+1))(3/16)^N. Choose c small and apply the same finite sampling and feasibility argument as the companion. This proves the rate for any fixed real exponent in scope. The proof gives no claim that all Taylor moments are individually well conditioned, and the sparse projection uses the strict prior l>0.

## Replay and attribution

Run `python3 check.py | cmp - replay.txt`. This rational replay verifies the Cauchy Gram ratio for several exact omitted-index certificates; it does not certify either the analytic readout noise or optimality numerically. Classical Müntz approximation normally addresses density under weaker hypotheses (e.g. [Borwein and Erdélyi, full Müntz theorem](https://doi.org/10.1112/jlms/54.1.102)); the specific bounded-gap, away-from-zero quantitative device is proved directly here. This is an extension of the mathematical material observation model, not a manufacturing or full elastic inverse claim.
