# Measuring the missing orientation of a sparse conductor

Research draft, not peer reviewed. This is a positive and negative
observation result for the **same** promise class: binary cubic
periodic masks with 18-neighbour winding rank three and surplus
K=o(L) above the sharp rank-three minimum. It uses the
[uniform near-minimum transport law](vanishing-excess.md).
It is not a claim that two-point functions predict general
composites or that noisy physical point measurements are exact.

## 1. Two signed pair differences are enough

For a high voxel set H and i<j, let
$$
 C_{ij}^\pm=\#\{x\in H:x+e_i\pm e_j\in H\},\qquad
 D_{ij}=C_{ij}^+-C_{ij}^- .
$$
Here e_i is a unit lattice step and all positions are periodic.
These are directional two-point correlations times L³,
with no angular or reflection averaging. The lift is physical:
for L sufficiently large, every 18-neighbour diagonal link
in the given coordinate plane is counted exactly once by
one of these two counts.

Let J=K+1 and let s∈{−1,1}³/± be the body-diagonal orientation
in the transport law. Then
$$
 C_{ij}^++C_{ij}^-=\frac{3L}{4}+O(J),\qquad
 D_{ij}=s_i s_j\frac L4+O(J).                                    \tag{1}
$$
For an exact minimum at L divisible by four, the errors vanish.
Indeed, in the canonical orientation the six paths in the
[rigidity table](rigid-carrier.md) use L/4 copies of each
listed allowed direction (with its two choices on each
long path). In each coordinate plane two direction
kinds have equal signs and one has opposite signs.
In the near-minimum case each count changes by O(J):
there are O(J) exceptional path steps and extra
physical links, by the quantitative geometry.
A reflection with coordinate signs s
swaps the equal/unequal labels precisely when s_i s_j=−1.
Coordinate permutations just permute the counts. This proves (1).

For sufficiently small J/L either pair difference sharing
one common axis with the other, say D_12 and D_13,
has a nonzero sign; together they give all products s_i s_j.
Measurements that estimate the **normalized** pair
differences D_ij/L³ to error o(L⁻²) suffice. A fixed
absolute error in that statistic is not enough as L grows.
Among randomly sampled high sites rather than uniformly
sampled volume, the expected signed observation is
D_ij/|H|=s_i s_j/9+o(1), a nonvanishing margin.
For example under a uniform high-site sampling oracle
with replacement and exact neighbour bits, read the
four needed neighbours per sample. Hoeffding on the
two [-1,1] averages then gives O(log(1/δ)) high
samples for failure probability δ. Obtaining the high
sample is a separate observation capability.

The continuum tensor can therefore be predicted without
recovering the interleavings. It has leading diagonal
η+(6/5)√η/L², regardless of orientation, and off-diagonal
formula
$$
 (\mathcal K_{L,\eta})_{ij}
   =\frac85\sqrt\eta\,
      \bigl[S_2(e_i+e_j)-S_2(e_i-e_j)\bigr]
     +O\!\left(\frac{\eta}{\log(L/J)}
                        +\frac{\sqrt\eta\,J}{L^3}\right),
        \qquad i\ne j.                                         \tag{2}
$$
Alternatively two **sign** differences identify the full
leading matrix and its four possible orientations. The rank
and near-minimum occupancy assumptions are essential; the
statistics in (2) do not establish those assumptions for a
general medium.

## 2. Folding loses information even at every order

For any fixed list of offsets, average its joint phase
distribution over all signed coordinate permutations, using
a uniform translation origin. Call this a folded k-point
observation. Any two reflected copies of a mask give **exactly**
the same such observations for every k, by relabelling
the spatial symmetry in the average. The four reflections
needed to generate the four body diagonals preserve the
volume, rank and all folded data. The conductivities in a
fixed laboratory frame need not be the same. This argument
does **not** say the fully oriented pair statistics are
equal; (1) is exactly how they differ.

To express how much is lost, write the possible leading tensors
as \(A_s=a I+b u_su_s^\top\), where \(u_s=s/\sqrt3\) and
$$
      a=\eta+\frac45\frac{\sqrt\eta}{L^2},\qquad
      b=\frac65\frac{\sqrt\eta}{L^2}.
$$
Measure multiplicative point-prediction uncertainty by
max(\hat k/k,k/\hat k). For a given e the best folded-only
prediction to leading order is the geometric mean of
the smallest and the largest eᵀA_s e, with factor
the square root of their ratio. The relative error in
the asymptotic matrices is o(1) uniformly because their
smallest eigenvalues are proportional to
η+√η/L². This minimax result is sharp within the promise
class: the upper uses the list of four leading
possibilities, and the lower can use a reflected family
with exactly the same folded data.

For distinct body diagonals |u_s·u_t|=1/3. On their
two-dimensional span the determinant of
\(A_s A_t^{-1}\) is one and its trace is
\(2+b^2(1-1/9)/(a(a+b))\), by the rank-one inverse formula.
The worst directional endpoint ratio over e and
orientations is therefore
$$
     1+z+\sqrt{z(z+2)}, \qquad z=\frac49\,\frac{b^2}{a(a+b)}.
$$
There are finitely many pairs, so maximizing over directions
and then pairs is equivalent to taking this largest
generalized eigenvalue. In the graph-dominated limit ηL⁴→0,
the ratio tends to (7+2√6)/5 and the worst **directional
point-prediction factor** tends to (1+√6)/√5.
At finite scaled contrast use the displayed formula.

For prediction of the whole tensor under a Loewner
multiplicative metric the optimal folded-only factor is
\(\sqrt{(a+b)/a}\) to leading order, tending to √(5/2)
in the graph-dominated limit. Indeed any simultaneous
upper and lower prediction tensor can be averaged over
the cubic symmetry group while preserving feasibility
of the inequalities for all four options. The averaged
prediction is isotropic. Its necessary and sufficient
interval is \((a+b)/f \le p\le fa\) for factor f,
minimized by \(p=\sqrt{a(a+b)}\). This tensor factor
differs from the directional factor because a separate
best scalar prediction is allowed for each direction
in the latter problem.

## 3. Exact point-label query order for the orientation

Suppose L and the promise hold and the high mask has
unknown translation. An exact point-label query reads
one voxel. For sufficiently small J/L,
**Θ(L²)** point-label queries are necessary and
sufficient for the unknown orientation, with constants
independent of the mask (and with a deterministic
zero-error upper algorithm).

For the upper bound scan all L² sites on the plane
x_1=0 and explore the full 18-neighbour occupied
components touching it, querying every neighbour of each
reached occupied site. The rank-three carrier is connected
and contains a loop with nonzero x_1 winding. Projecting
the loop onto coordinate x_1 visits every layer since
the projected step changes by at most one. Thus the
exploration reaches the whole carrier component.
At most K occupied sites are outside it; missing some
of those changes the pair counts by only O(K). The
sign margin (1) persists. The number of label queries,
with repeats cached, is at most L²+18|H|=L²+O(L).
No query of a conductivity tensor or of an already
segmented component is needed in this oracle. The
promise about rank, however, is given to the algorithm,
not discovered from low-order summary statistics.

For the lower bound take two orientations of the same
exact-minimum witness at the given period (an
interleaving when L is divisible by four), chosen
equally likely, and in each case translate the mask
uniformly over the torus.
The forms A_s have distinct diagonal directions. All
folded side information is identical. For a fixed
deterministic seed of any adaptive q-query algorithm,
consider its prescribed positions before a first high
answer, i.e. along the all-zero response path. For
each orientation the probability of a hit is at most
q|H|/L³ by the union bound over those fixed positions.
On all-zero responses the algorithm has some default
orientation; even perfect processing after a hit yields
equal-prior success at most (1+q|H|/L³)/2, because only
hits under the other orientation can improve on the
default's prior success 1/2. Averaging over seeds
preserves the bound. Thus success at least 1−δ on
every input, for fixed δ<1/2, needs
q≥(1−2δ)L³/|H|=Ω(L²). The known interleaving lower
family, and even supplying its full folded statistics,
do not weaken the conclusion for unknown translation.
This fixed-budget bound is not a claim about noisy
label channels, projection oracles, or cost of a real scan.

## Related work and reproduction

Two-point nonuniqueness is well established, for example
[Jiao, Stillinger and Torquato (2010)](https://doi.org/10.1103/PhysRevE.82.011106).
Their result concerns ambiguity in general oriented
pair descriptors; the reflection ambiguity here is an
explicit loss of orientation caused by folding.
Existing [three-point conductivity approximations for clustered media](https://doi.org/10.1103/PhysRevMaterials.9.055601)
address a much wider material class and numerical
predictive accuracy. The present positive exact-order
asymptotic is in a sharply specified extremal promise
class instead. No priority or experiment is claimed.

The [checker](sparse_observations.py) verifies exact signed
pair counts and full folded pair equality for reflected
interleavings, constructs the plane-plus-component
oracle, and checks the generalized-eigenvalue algebra
symbolically. Its [frozen output](sparse-observations-check.txt)
is reproduced with Python and SymPy:

~~~sh
set -o pipefail
python3 -B sparse_observations.py | cmp - sparse-observations-check.txt
~~~

Quantitative prediction and observation bounds follow
from the analytic carrier theorem and the query proof,
not from finite test performance.
