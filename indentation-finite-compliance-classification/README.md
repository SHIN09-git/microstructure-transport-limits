# Complete finite-spectrum classification of passive normal-indentation aliases

Author self-check; frictionless quasistatic homogeneous isotropic half-space, not actual indentation data or experimental validation. Uses the established normal kernel and optional lateral readouts of [On the Measurement of two Independent Viscoelastic Functions with Instrumented Indentation Tests](https://doi.org/10.1007/s11340-017-0342-7). The [two-material counterexample](../indentation-passive-plateau-aliases/README.md) matches all four plateaux and the entire normal transfer. Here the exact ambiguity can be enumerated whenever that normal compliance has a finite relaxation spectrum.

Use G,K positive operational Maxwell moduli with strictly positive relaxed plateaux, finite instantaneous plateaux, and H=K+G/3. Let N=4/M=1/G+1/H be the known normal compliance. Even if the constitutive class initially permits arbitrary positive relaxation measures, suppose N is the exact rational Stieltjes response

    N(s)=n∞+sum_(j=1)^n w_j/(s+p_j),
    w_j>0, 0<p_1<...<p_n.

Let its distinct negative-axis zeros be −z_1,...,−z_n, strictly interlacing p_1<z_1<p_2<...<p_n<z_n. Let a∞=1/G∞ be known. The positive/finite reciprocal property used here is standard Stieltjes/complete-Bernstein duality, or follows in the rational examples directly from strict root interlacing and residue signs.

**Classification.** Every physically compatible shear compliance A=1/G is one of the finite candidates

    A(s)=a∞ ∏_(z∈Z) (s+z) / ∏_(p∈P) (s+p),

where P and Z are subsets of the listed poles and zeros with the same cardinality, interlacing in the Stieltjes order within the subsets; the empty case is A constant. To retain a candidate apply these tests:
1. At every p in P its residue is positive and ≤ the observed residue w_p, and n∞−a∞>0. Thus B=N−A is Stieltjes with strictly positive high limit (delete any zero residues).
2. If relaxed shear is independently specified, require A(0)=1/G0, or product_{Z} z / product_P p=G∞/G0. If bulk endpoints are separately supplied, compare them with K(0),K(∞) computed as below.
3. With G=1/A, H=1/B, K=H−G/3, require K(0),K(∞)>0. At each z∈Z, the derivatives of A and N at s=−z must satisfy |N'|≤4|A'|. This is exactly the nonnegative bulk increment condition at every shared pole (equality permits a vanishing bulk increment).

These tests are both necessary and sufficient. In particular the exact normal compliance with finite spectrum and known instantaneous shear admits a **finite**, not continuous, set of compatible bulk/shear spectra. Before discarding any candidates, their number is at most binom(2n,n).

## Why this list is exhaustive

For a passive Maxwell modulus with positive finite endpoints, the reciprocal is a positive Stieltjes compliance with no zero-rate singularity. Positive spectral measures for A+B cannot cancel, so each of A,B uses only the poles of observed N; their residues split each w into nonnegative parts. A rational Stieltjes compliance with positive high constant and positive retained residues has simple negative zeros and strict interlacing; G has positive Maxwell increments at those zeros. A G pole cannot occur in −G/3 alone because that would give a negative bulk increment. It must be shared by H, so each A zero is also B zero, equivalently an N zero (and it cannot be a remaining N pole). At any shared pole −z the increment of G is −1/(z A'(−z)), with A'<0; likewise for H. Therefore the bulk increment is nonnegative iff |B'|≤3|A'|, equivalently |N'|≤4|A'| since both derivatives are negative. All unshared H poles contribute positively. With the lower base K(0)>0 there is no other sign restriction. This proves exhaustiveness and sufficiency. There are at most sum_{j=0}^n binom(n,j)^2 subset choices. Reciprocal Stieltjes representations exclude a hidden continuous component even when it was not ruled out a priori.

## Generic uniqueness versus exact engineered aliases

With G∞ and G0 known, the ratio test alone selects at most one pair of sets unless two distinct interlacing subset products z/P coincide. In the open interlacing parameter space of N (coordinates p,z and positive n∞), each such equality is a proper algebraic condition: after clearing denominators the two distinct monomials involve different variables from the distinct subsets. Thus generic exact data compatible with the model and free coordinates do not have such a collision. This generic statement does not discount engineered or near-colliding spectra, does not assert a stable inverse, and is not a probabilistic conclusion about any materials population. Our explicit example has p={1,4}, z={3/2,6}, and G∞/G0=3/2 exactly equals 1.5/1 and 6/4. Both pass all tests, and no other subsets pass that ratio for this spectrum. Their full normal admittance and all four endpoint moduli are identical.

Even though the list is discrete, its selection can be unreliable when estimated roots or endpoint ratios have uncertainties comparable to differences of those candidate log products. No root-stability rate or noisy model-count guarantee is claimed. A lateral response measuring H directly resolves the finite choice in exact data.

Run `python3 check.py | cmp - replay.txt`. Exact enumeration for the two-pole example certifies the two, and only two, candidates. The analysis does not claim that the experimental half-space and positivity assumptions always hold.
