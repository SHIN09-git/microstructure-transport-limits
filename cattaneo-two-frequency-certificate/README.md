# Any two positive frequencies certify the collocated Cattaneo threshold

Research note, author checked, not peer reviewed. The [collocated thermal-mode theorem](../cattaneo-collocated-stieltjes-threshold/README.md) proved that homogeneous Maxwell–Cattaneo response Z_a is a positive Stieltjes relaxation exactly for a≤1/4. Here **two distinct positive real driving frequencies** suffice to exhibit a violation at every a>1/4 in that exact model, without measuring a buried temperature, continuing the spectrum analytically, or knowing a constant real contact offset. Each reading must be a calibrated **complex** collocated impedance (both quadratures); phase-only, beam-averaged, or noncollocated traces are not silently included. These are ideal Cattaneo-versus-positive-relaxation model statements, not a reanalysis of any experimental dataset.

## 1. Contact-independent test from positive relaxation

Write each observed frequency as iω, let R_j=Re Z(iω_j), B_j=−Im Z(iω_j)/ω_j, and Ω_j=ω_j². The contact-independent statistic is
```
N=(B_1−B_2)(Ω_2 B_2−Ω_1 B_1)−(R_1−R_2)².
```
For every collocated passive relaxation (Z(p)=R+int dmu(t)/(p+t)) with (muge0), this statistic is nonnegative. Indeed define the nonnegative weighted measure
```
dσ(t)=dμ(t)/[(t²+Ω_1)(t²+Ω_2)].
```
Then B_1−B_2, R_1−R_2, and Ω_2 B_2−Ω_1 B_1 are respectively (Ω_2−Ω_1) times its zeroth, first and second moments. Hence N is the squared frequency-square difference times its nonnegative moment determinant. The three weighted moments are finite for the Stieltjes class under the preceding bound. The real offset R cancels, and a common positive multiplicative instrument calibration only rescales N by its square. A positive N is just a necessary condition for an arbitrary unknown spectrum; it is **not** a sufficiency or unique recovery theorem outside the specified Cattaneo family.

## 2. Exact strict violation for every above-threshold pair

Use the dimensionless Z_a of the previous note. Put A=4a and x=2 Re sqrt(a−ω²+iω), on the physical square-root branch. For A>1 and ω>0, one has (1<x<sqrt A); real and imaginary parts of the square root and direct division give
```
Ω(x)=x²(A−x²)/[4(x²−1)],
R(x)=x(x²+A−2)/(x^4−2x²+A),
B(x)=2(x²−1)(2−x²)/[x(x^4−2x²+A)].
```
Indeed if the root is x/2+iω/x, the real equation is equivalent to the stated Ω. Its derivative with respect to x² is (-[(x²−1)²+(A−1)]/[4(x²−1)²]), so distinct positive frequencies give distinct x,y in the indicated interval. Substituting and factoring yields
```
N = −(x−y)² [A+x²y²−x²−y²]
          · [Axy+(x²−2)(y²−2)]
      / [xy(A+x^4−2x²)(A+y^4−2y²)].
```
This is an exact rational identity, also checked by symbolic equality in the replay. Each denominator factor is strictly positive for A>1. The first bracket is (A−1)+(x²−1)(y²−1)>0. The second is positive if both squared values lie on the same side of 2. Otherwise the negative product has magnitude at most A−2, since the smaller squared value is >1 and the larger is <A, whereas Axy>A. Therefore N<0 for any distinct pair above the threshold. Below threshold the exact relaxation measure has genuinely spread support, so its moment determinant is strictly positive. At a=1/4 the measure is one atom and the statistic is exactly zero. This gives the exact sign trichotomy on the model, without an asymptotic high-frequency restriction.

One may compute the test with dimensional driving frequencies and impedances: rescaling both frequencies by a common positive unit factor contributes only a positive overall scale to the sign, as does a common positive gain. The square-root normalization is used in the proof and the illustrative margin below, not required to test sign when the two measured quadratures and relative frequencies are calibrated.

## 3. A certified finite example and its noise margin

Take a=17/64, ω_1=1 and ω_2=2 in normalized units (the lateral wave number is sqrt(17/16) times its threshold). Exact rational intervals for the square roots certify
```
N < −0.00064.
```
An explicit robustness rule comes from U=B_1−B_2, V=Ω_2 B_2−Ω_1 B_1 and D=R_1−R_2. If each complex reading has absolute error at most δ, the respective perturbations obey `u≤δ(1/ω_1+1/ω_2)`, `v≤δ(ω_1+ω_2)`, `d≤2δ`, and
```
|error in N| ≤ |U| v + |V| u + uv + 2|D| d + d².
```
In the specified example, interval upper bounds |U|<0.279, |V|<0.075, |D|<0.147 give this error <0.000617 at δ=1/2500. Thus the negative sign persists for both quadratures perturbed within that absolute budget in normalized units. This is one exact model example, not an instrument precision specification. As the threshold is approached the certificate necessarily becomes small; a failed noisy detection cannot be taken as proof of Fourier dynamics.

## Replay

With Python 3 and SymPy, run `python3 check.py | cmp - replay.txt`. It verifies the symbolic rational factorization and the negative margin using integer-square-root rational enclosures (no floating-point sign tests). No optical experiment or raw measurement is used.
