# Heterogeneous necks on a sparse carrier: exact series limit

Research draft, not peer reviewed. This removes the common
radius restriction of the
[rounded sparse crossover](rounded-crossover.md) for
**exact-minimum** carriers with period L divisible by four.
It is a continuum law for the prescribed local tubular edits,
not a probability model for all manufacturing defects.

## 1. Statement

Start from an exact rank-three minimum of side L=4m.
After the canonical cubic orientation the full high
18-neighbour graph is the six-path K₄ described in the
[rigidity result](rigid-carrier.md). It has no high
face links. Every prescribed step is therefore an
alternating contact and belongs to exactly one path.
Allow any interleaving of the allowed steps on the
three long paths. At contact j independently choose
gap or bridge with radius fraction λ_j and
T_j=log(1/λ_j). Keep that choice and fraction fixed
along the contact's physical unit edge. An unmodified
edge has T_j=∞. Central inclusions inside the allowed
radius 1/16 may also be present, as in the rounded
crossover. Put ε=√η and
$$
 w_j=\epsilon\begin{cases}
    \tanh(4\epsilon T_j/\pi),&\text{gap},\\
    \coth(4\epsilon T_j/\pi),&\text{bridge}.
 \end{cases}
$$
For each of the six paths set its series resistance
$$
 R_{ab}=\sum_{j\in ab}w_j^{-1}
$$
and define the tensor form
$$
 F_L(e)=L^{-1}\min_{u_0,\dots,u_3}
       \sum_{a<b}\frac{(u_b-u_a+e\cdot W_{ab})^2}{R_{ab}}.         \tag{1}
$$
Here W records physical winding shifts of the four
vertices, with zero on the star tree and the canonical
chord windings. In the joint limit L→∞, η→0 and
T_min=min_j T_j→∞,
$$
 k_{L,\eta}(e)=\eta |e|^2+F_L(e)
   + O\!\left(\frac{\eta|e|^2}{\log L}
       +F_L(e)\left[\epsilon+\frac1{T_{\min}}+\frac1L\right]\right).
                                                                    \tag{2}
$$
The estimate is uniform in the choices, including an
unbounded spread in the w_j. The target is the actual
series resistance of each path, not the average
conductance, count of bridges alone, or a percolation
indicator. It holds both when the paths dominate and
when the ambient η contribution dominates.

This statement does **not** yet apply to arbitrary
extra voxels at the same time as arbitrary radius
ratios. A plateau or shortcut among nearly-minimal
paths can specifically bypass the most resistive
contact. Homogeneous radius bounds for that larger
class were proved separately.

## 2. Weighted local lower bound

The finite Robin coefficients on every contact
satisfy α_(j,±)=w_j[1+O(ε+1/T_min)] and
α_max=O(ε+1/T_min), uniformly in the edit.
Use the center averages in the fixed high remnants,
with the spherical extension if any central ball
has a lower coefficient. The sharp transfer in a
face-free mask gives a squared error at most
C E_h between outer contact means and center
differences before weighting. After weighting by
α_(j,−), the error is at most Cα_max E_h.
Completing the square with the disjoint tube energy
gives
$$
 E_{\rm loc}\ge \frac{1}{1+C\alpha_{\max}}
        \min_z\sum_j \alpha_{j,-}(\Delta z_j)^2 .
$$
The minimum for w_j is exactly L³F_L(e):
on each path the voltage drops are proportional
to the resistances and sum to its prescribed end
difference including the winding jump. This is true
in the lifted graph regardless of ratios between
adjacent weights. Relative comparison of all the
positive edge weights gives the same relative
comparison of the minima.

Add η L³|e|² by the periodic residual identity
of the [rounded crossover](rounded-crossover.md).
The high remnants and contact tubes occupy O(L)
volume. A gradient slack 1/L in the low comparison
costs O(η L² |e|²), and the relative high and low
losses on F_L are absorbed by the error in (2).
This gives the lower bound after normalization.

## 3. Upper bound with voltage drops concentrated at a few links

The weighted minimizer can have a large voltage jump at
a single neck. Using a globally uniformly Lipschitz
correction would therefore be unjustified. Instead use
a separate spatial construction on the six routes and
handle the short branch neighbourhoods directly.

Fix gauges for the four branch voltages of (1). Their
variation is bounded by an absolute constant times |e|,
independent of all ratios of series weights: the sorted-gap
current argument on this fixed connected quotient graph
prevents any gap larger than the maximum affine chord
shift. Along a path the actual voltage drops
\(\Delta_j\) minimize its weighted series energy, with
one sign and total magnitude O(L|e|). In particular
\(\sum_{j\in ab}\Delta_j^2=O(L^2|e|^2)\) uniformly,
even for a single nearly insulating neck.

Parameterize each path along its distinguished spatial
coordinate. It increments by one on every step, for
any admissible interleaving. Interpolate the prescribed
voltage on this coordinate, linearly between consecutive
integer sites, and denote it by f_ab. Its squared
derivative integral is \(\sum\Delta_j^2\).
Extend it constantly beyond the endpoints for this
local construction. The full voltages and affine
corrections on the chosen lifts are O(L|e|). Each route
has coordinate widths at most L/2, so its
o(L)-neighbourhood has disjoint nontrivial periodic
copies. The affine correction constructed there
is well-defined on the torus.

Let R=L^(1/4). The six route tubes of radius R are
disjoint outside balls of radius C R about the four
branch sites, by the
[fixed envelope separation](rigid-carrier.md).
For a route use the log cutoff χ(d) from a fixed
inner radius to R, where d is its spatial distance.
In that tube, away from the branch neighbourhoods,
take the correction \(\chi(d)[f_{ab}(t)-e\cdot x]\),
where t is the distinguished coordinate. Its bulk
energy is bounded by
$$
 C|e|^2\left(\frac{L^3}{\log R}+L^2R^2\right).
$$
For the cutoff term use the arclength O(L) tube
volume bound and the O(L|e|) voltage size. For
the derivative term, each transverse slice of the
route's radius-R neighbourhood has area O(R²):
all nearby points of the route have distinguished
coordinates within R, hence arclength O(R) because
that coordinate advances on every step. Integrate
the derivative energy of f_ab against this bound,
and also include the smaller affine-gradient term.
This estimate allows any interleaving.

Within the branch balls use an ordinary periodic
Lipschitz extension of the discrete carrier
correction, of size O(L|e|) and Lipschitz constant
O(L|e|). Such a rough extension exists because
distinct lattice sites are at least one apart.
Blend in a shell between the two ball radii C R
and 2C R, where the route tubes are disjoint.
Both prescriptions match the high site values
there; the ball and shell gradient cost is at
most O(L² R³ |e|²) by the crude Lipschitz bound.
Hence the periodic ambient correction has
Dirichlet energy O(L³ |e|²/log L), even when
several voltage drops are concentrated. The
constant affine part adds exactly η L³|e|² in
the low-phase comparison by periodicity.

Sample this field for low-cube index values, and use
the prescribed series voltages as high-cube values.
Use the explicit rounded profiles in a fixed-width
neighbourhood of the actual routes, blending only
in low phase outside the contact tubes. Exterior
local star and blend costs there are also lower
order. Away from branches the log cutoff is one
in the relevant fixed-radius stars. Their local
sample differences are bounded by sums of the
boundedly many neighbouring interpolated drops;
each squared drop is charged only a bounded number
of times by the monotone progress coordinate.
The star gradient and blending energy there thus
cost O(η L²|e|²). Near branches at most O(R) such
stars are needed, with the rough O(L|e|)
oscillation bound, costing O(η R L²|e|²).
Inside a full tube the two endpoint constructions
match, so use its α_(j,+) transverse coefficient
and its axial charge. The latter summed against
the squared drops is \(O(\alpha_{\max}+
\lambda_{\max}^2)\) times their weighted energy.
Outside tubes the high part is constant. If
central inclusions are present, use monotonicity
from the otherwise identical unpunctured upper
trial. This proves (2) without assuming uniform
conductance ratios or a low-energy gradient
bound independent of the neck distribution.

## 4. Rare narrow bridges give a finite random network

One consequence concerns a specific stochastic
radius model with **no actual broken bridge**.
Use only bridges. At each contact independently
choose a narrow bridge with probability p_L∼c/L,
and otherwise a wide bridge. Their log radii
are T₁≥T₀→∞. Let
\(\epsilon T_1\to0\), \(\eta L^2 T_0\to0\), and
\(T_1/(L T_0)\to r\in[0,\infty]\).
The counts N_ab of narrow radii on the six paths
are independent binomials with lengths Lℓ_ab/4,
where ℓ=(1,2,2,1,1,2). Thus jointly they converge
to independent Poisson counts with means cℓ_ab/4.

If r is finite, the random tensor \(L^2 T_0\mathcal K\)
converges in distribution to the quadratic form
$$
 \frac{\pi}{4}\min_{u}\sum_{a<b}
   \frac{(u_b-u_a+e\cdot W_{ab})^2}{\ell_{ab}/4+r N_{ab}}.        \tag{3}
$$
Indeed all contacts have the short-log bridge
asymptotic w∼π/(4T). Divide each series resistance
by L T₀, and apply (2). The minimum is continuous
in the bounded graph weights: branch minimizing
values can always be taken in a bounded gauge,
by the ordered-gap argument. The scaled ambient
contribution and error tend to zero uniformly,
since \(F_L\le C|e|^2/(L^2T_0)\) for these inputs.
This also permits weights zero in the limiting
graph. For r=∞ take the denominator to be infinite
if N_ab>0 and ℓ_ab/4 otherwise. A path containing
a narrow bridge is absent **at that scale** even
though its high phase is connected in every actual
sample. For r=0 the leading network is deterministic
despite the sparse variations.

At r=∞ the rank of the leading tensor equals the
cycle rank of the surviving subgraph. The injective
winding map on the full K₄ cycle space remains
injective on its subspaces. Rank three is retained
if and only if all six paths survive, because
removing any link of K₄ lowers its cycle rank.
Thus
$$
       \Pr(\text{all three leading eigenvalues positive})
                   =\exp(-9c/4).
$$
This is not a finite-period percolation probability
or a prediction for generic defect distributions.
A lower-scale response is present when the leading
tensor is singular; (2) continues to compare it
with the full weighted graph and ambient term.

## Reproduction

The [exact checker](heterogeneous_necks_check.py)
assigns disparate rational strengths to actual lifted
edges, compares the full and six-path exact graph
tensors, and enumerates the 64 surviving K₄ subgraphs.
It also checks a single-defect direction in the
resistor model. Reproduce the
[output](heterogeneous-necks-check.txt) with Python
and SymPy:

~~~sh
set -o pipefail
python3 -B heterogeneous_necks_check.py | cmp - heterogeneous-necks-check.txt
~~~

The continuum claim and stochastic limit use the
variational proof; they are not estimated from
the finite graph tests. Related high-contrast
network methods include
[Borcea and Papanicolaou](https://doi.org/10.1137/S0036139996301891).
The weighted series law here describes edge-core
perturbations in a specified sparse periodic
continuum, with a separately accounted ambient
conductivity. No experimental or priority claim
is made.
