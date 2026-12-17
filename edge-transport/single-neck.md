# A single positive neck can remove one leading transport mode

Research draft, not peer reviewed. This consequence of the
[heterogeneous series law](heterogeneous-necks.md) isolates one
local geometric change, with **no actual disconnected bridge**.
It controls a simultaneous large-period and large-contrast limit,
not a finite material failure test.

## Statement

Take a canonical exact-minimum rank-three carrier at L=4m.
Use wide positive bridges on all alternating edges, with
\(T_A=q\log L\), q>0. In the comparison material keep
every bridge except one at the same width; on that one
contact use \(T_B=L^\gamma\), where γ>1. The modified bridge
still has positive radius. Use constituent contrast
η=L⁻ᵖ with p>2γ. Let the one modified contact lie on
the short chord path 12 of the K₄. Then for the unit direction
\(e_*=(1,0,-1)/\sqrt2\),
$$
 k_{\rm wide}(e_*)\sim \frac{\pi}{5q\,L^2\log L},\qquad
 k_{\rm one\ neck}(e_*)\sim \frac{\pi}{8\,L^{1+\gamma}}.            \tag{1}
$$
The ratio tends to infinity as
\(\frac{8}{5q}L^{\gamma-1}/\log L\).
The two other eigenvalues remain of order
\(1/(L^2\log L)\) with their original leading coefficients.
All conductivities in this construction tend to zero.

The two phases can have exact matching fractions in
these two materials, and their partitions can be mapped
to one another by a periodic ambient homeomorphism.
The high phase in both has three independent physical
windings and the same unweighted contact graph; a low
component also winds in all three axes. For arbitrary
uniformly translated k-point phase words they satisfy
$$
       D_k\le \frac{\pi}{768}\,k L^{-3-2q}.                      \tag{2}
$$
This compares positive radii, not changes of an abstract
minimum cut. It is not equality of oriented correlation
tables and supplies no fixed-contrast finite value.

## 1. Graph calculation and the single soft direction

Both bridges are in the short-log regime because
p>2γ. Thus their single-contact resistances r_A,
r_B from the local law satisfy \(r_j\sim (4/\pi)T_j\).
The original path 12 has series resistance R₀=Lr_A/4;
the modified version adds \(r_B-r_A\) to it.
Other path resistances remain \(R_0\ell\), with the
usual ℓ=(1,2,2,1,1,2).

In the other five links the direction e_* makes all
affine jumps zero in the canonical star gauge: it is
orthogonal to the two retained chord windings
(0,−1,0) and (−1,−1,−1). It has affine jump 1/√2
on chord 12. The return graph between nodes 1 and 2
has equivalent resistance 3R₀/2: by symmetry nodes
0 and 3 are equipotential, the two arms from node 1
have resistance R₀ in parallel, and the two arms from
node 2 have resistance 2R₀ in parallel. The branch
03 carries zero current. Hence the exact reduced
graph energy in that unit direction is
$$
 \frac{1}{2L\,[\,5R_0/2+(r_B-r_A)\,]}                            \tag{3}
$$
for the defected graph, and the same formula without
\(r_B-r_A\) for the wide graph. Their ratio at the
**graph** level is exactly
\(1+\frac{8}{5L}(r_B/r_A-1)\).
Since \(r_B\gg L r_A\), the series law (3) and p>2γ
give (1): both the ambient η and its error contribution
are negligible even on the slowed scale.

For completeness, the entire rank-one change follows
from the general cycle formula. Orient the six K₄
edges and let Y be the 6×3 matrix of oriented
fundamental cycles. Write W for the 3×3 row matrix
of their winding vectors and R for the diagonal
matrix of path resistances. For branch-incidence
matrix C, the affine path drops modulo C times
the branch voltages are represented by the vector
W e of cycle sums. Weighted least squares gives
$$
   F_L(e)=\frac1L\,e^\top W^\top(Y^\top RY)^{-1}W e.
$$
To verify this, write the current as a cycle
circulation Y I, by zero divergence at the branch
vertices. The resulting cycle potential balance is
\(Y^\top RY\,I=W e\) in one-period units, and the
dissipated energy gives the displayed expression.
Increasing one path resistance makes a rank-one
update to \(Y^\top RY\). In dimensionless resistance
units R₀, put \(u=(r_B-r_A)/R_0\). A Sherman–Morrison
calculation gives exactly
$$
 Q_{\rm defect}=Q-
       \left(\frac45-\frac{2}{5/2+u}\right)e_*e_*^\top
$$
in the normalized graph \(L^2 F_L/w_A\).
Its eigenvectors are unchanged and its other
eigenvalues are 2 and 4/5. The continuum comparison
is a uniform relative quadratic estimate here
because the smallest graph eigenvalue is much
larger than η. It preserves the leading coefficients,
not necessarily the exact finite continuum eigenvectors.

For a contact on any chosen path the leading
soft direction upon sending its resistance ratio
to infinity is proportional to \(W^{-1}y_f^\top\),
where y_f is that path's row of Y. The six choices
are the three coordinate axes for the long paths,
and the three body-diagonal-orthogonal lattice face
diagonals for the short paths. The
[exact control](single_neck_check.py) prints those six
directions and checks the complete rank-one graph
identity in all cases.

## 2. Actual topology and a single-contact data bound

As in the [two-width bridge geometry](equal-topology.md),
return each phase fraction to the original N/L³ by
removing one central low cavity from every nominal
high voxel. Choose their common radius in each
material so their total volume equals that material's
total added bridge volume. The difference in the
total cavity volumes between the two designs equals
the difference in added high volume in the **single**
changed bridge. Every cavity is strictly inside its
high cube, and both materials' cavity radii are
positive and at most the allowed interior radius
for large L.

All other bridges are geometrically identical.
The changed bridge has the same two sectors joined
by its open positive core. Radial homeomorphisms
inside that tube and the central cavity balls,
identity elsewhere and commuting with period
translations, map one complete phase partition to
the other. The same buffer-cube argument provides
a low component with all three windings in both
designs. Thus physical phase topology, not just
the voxel convention, is preserved. No equality
of cross-sectional areas of the altered neck
is implied.

The net difference of the one bridge's width contributes
\(\pi\kappa^2(\lambda_A^2-\lambda_B^2)/24\)
volume in the originally low sectors, with κ=1/8.
The cavity changes contribute the same amount in
opposite phase, in disjoint locations. The symmetric
difference fraction is consequently exactly
\(\pi(\lambda_A^2-\lambda_B^2)/(768L^3)\).
Couple translations and take a union bound over k
offsets to obtain (2). For fixed q, changing just
one edge therefore changes these global phase
word distributions even less than changing every
bridge, while it can suppress one tensor direction
by an unbounded factor in the specified limit.

The [checked output](single-neck-check.txt) verifies the
cycle matrix, the six weak directions, and representative
exact series ratios before applying the continuum theorem.
Use Python and SymPy:

~~~sh
set -o pipefail
python3 -B single_neck_check.py | cmp - single-neck-check.txt
~~~

The finite ratios in that transcript are graph diagnostics,
not certified finite continuum values. No experiment
or priority claim is made.
