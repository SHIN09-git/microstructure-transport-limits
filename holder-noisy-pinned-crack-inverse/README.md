# Sharp noisy recovery of one-dimensional pinned AT2 toughness under a Hölder prior

Research note, author checked, not peer reviewed. Model and registration are as in [the single-length inverse result](../single-length-pinned-crack-inverse/README.md). The observable is the complete curve of **damage-only** pin energies at a single supplied AT2 length. It is not a claim about uncertainty in real crack-loading experiments.

Fix λ>0, exponents 0<β≤1, bounds 0<m<M and a uniform Hölder seminorm bound L>0 for the period-one weight a. From the full pinned curve with arbitrary bounded absolute error δ in sup norm, the best worst-case recovery error in both L∞ and L¹ has the sharp order
```
δ^(β/(β+2))
```
for sufficiently small δ. Constants may depend on λ,m,M,β,L; in particular they are not uniform as the observation length tends to infinity. There is no finite-sampling optimality claim in this note.

## 1. Use an exact resistance coordinate to avoid differentiating a rough coefficient

For two candidate weights a_1,a_2 let E_i be their exact pinned curves and d_i the difference of their left and right impedances. Recall
```
(log E_i)' = −d_i/(λ a_i),     d_i' = (2a_i−(2E_i²+d_i²/2)/a_i)/λ .
```
Write R=a_1/a_2 and l=log E_1−log E_2, and use the (not necessarily normalized) coordinate y satisfying dy/dx=1/a_1. Its period lies in [1/M,1/m]; the transformation and its inverse are uniformly Lipschitz. All functions below are evaluated in this common coordinate, and derivatives subscript y are with respect to it. Then d_1−R d_2=−λ l_y. Subtract the impedance equations after multiplying the second by R, use the product rule for the Lipschitz d_2 and Hölder R, and substitute that identity. The result, in distributions, is
```
−λ l_yy = (2/λ)(R² E_2²−E_1²) + R d_2 l_y − (λ/2) l_y² − d_2 R_y .
```
The terms with no distribution derivatives are continuous. To see the algebra, before substitution put Y=d_1−R d_2. The y derivative of Y is `(2/λ)(R²E_2²−E_1²)−(R d_2 Y)/λ−Y²/(2λ)−d_2 R_y`, giving the formula. This step is why the inverse estimate need not assume a derivative of a in L∞.

## 2. A smoothed maximum argument

Let δ=∥E_1−E_2∥∞. Then ∥l∥∞≤Cδ. The impedance equation and the Hölder prior give a uniform C^{0,β} norm of l_y (use −(d_1−R d_2)/λ); hence ∥l_y∥∞≤C δ^(β/(β+1)) by a finite difference over distance δ^(1/(β+1)). The latter estimate holds on the uniformly bounded positive-length period for small δ.

Choose a nonnegative smooth mollifier of scale r and unit mass on this period. Test the distribution equation at a point y_0 where its convolution R_r with R is maximal. Write b=max R−1; to bound the opposite sign exchange the two weights, so consider b≥0. On the test support R is at least 1+b−C r^β, since the convolution approximates R uniformly by O(r^β) and R has a Hölder modulus. Thus the convolution of R²E_2²−E_1² is at least c b−C(r^β+δ). The term with l_yy has magnitude at most C δ/r² by moving its two derivatives to the mollifier. The lower-order l_y terms cost at most C δ^(β/(β+1)).

For the drift term d_2 R_y, subtract the constant d_2(y_0), which vanishes against the mollifier because (R_r)'(y_0)=0. Integrate the residual by parts and subtract the constant R(y_0) in the resulting integral. The derivative of (d_2−d_2(y_0)) times the test function has uniformly bounded L¹ norm: d_2 is uniformly Lipschitz and its deviation on the support is O(r). Hence the drift term costs at most C r^β. This works regardless of the sign, zeros or flat components of E_i'.

We obtain `b≤C(r^β+δ/r²+δ^(β/(β+1))+δ)`. Set r=δ^(1/(β+2)) for small δ. The same estimate with a_1 and a_2 swapped bounds their ratio in the other direction, giving ∥a_1−a_2∥∞≤C δ^(β/(β+2)). For data within δ of the true pinned scan, choose any coefficient in the admitted prior that fits within δ (or a best-fit coefficient; uniform Hölder compactness and the elementary uniform forward variational comparison give existence). The two scans differ by at most 2δ and the asserted upper bound follows. This is an information estimate, not an optimizer or computational-cost claim.

## 3. Matching lower via a translated microprofile

Choose a_0 strictly between m and M and a fixed small η>0. Set
```
a_(±,N)(x)=a_0 ± η N^(−β) cos(2π N x).
```
Both satisfy the fixed Hölder prior for sufficiently small η independently of N, are translates by half a microperiod, and have L∞ and L¹ separation of order N^(−β). The small-cell Floquet proof from the inverse note uses ε=1/(Nλ). Both profiles have the same trace, since their entire periodic weights are translates, and the same leading ε·〈1/a〉 in the p_12 transfer entry. Compare their ordered-integral expansions at each physical pin: the generator difference is O(N^(−β)), each odd term of degree k≥3 contributes at most C^k k N^(−β) ε^k/k! to their difference, and even terms in p_12 vanish. Thus their p_12 entries differ by O(N^(−β) ε³) uniformly in pin, while each is at least cε and the common `sqrt(trace²−4)` is O(ε). The exact transfer formula gives
```
∥E_(+,N)−E_(−,N)∥∞ ≤ C N^(−(β+2)).
```
Choose N of order δ^(−1/(β+2)) sufficiently large so this is at most 2δ. The midpoint is a common admissible noisy curve and the two coefficients are separated by order δ^(β/(β+2)). The triangle inequality proves the claimed lower bound in either norm. This compares exact nonlinear scans, not just the multiplier of the linearization.

## Replay

Run `python3 check.py | cmp - replay.txt`. The replay checks the weak signed shift scaling of the nonlinear transfer matrices for a synthetic cosine microprofile, as a floating regression. The proofs do not use these numbers, assume experimental noise, or claim a finite-grid optimal policy. The supplied spatial registration is essential to interpret the pointwise reconstruction.
