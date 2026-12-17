# Smallest three-dimensional edge-winding carriers

Research draft, not peer reviewed. This result concerns binary cubic voxels on
an integer-period three-dimensional torus. It supplies the exact smallest
voxel geometry that can support three square-root transport
eigenvalues, in the sense of the [fixed-cell contact law](README.md). It is
not a percolation threshold or a measured material response.

## 1. Exact budgets

Use the face graph F and the 18-neighbour graph E on the high voxels. A
step in E changes one or two coordinates by ±1. Physical links with
different shifts are retained even when they have the same endpoint pair
in the quotient (notably at period two). Let r_E be the dimension of the
real span of the lifted winding vectors.

**Theorem.** For every integer period L ≥ 2, the minimum number of high
voxels with r_E ≥ r is
$$
  n_1(L)=L,\qquad n_2(L)=\left\lceil\frac{3L}{2}\right\rceil-1,\qquad
  n_3(L)=\left\lceil\frac{9L}{4}\right\rceil-2
          +\mathbf 1_{\{L\equiv3\bmod4\}}.
$$
Every budget is attained by a mask with zero face-winding rank. In
particular n₃ is also the exact budget for three eigenvalues of order
√η for fixed L as the phase-conductivity ratio η tends to zero.
The proof of the rank-three minimum uses an exact finite classification
of 15 abstract graphs, independent of L. The classification and the
odd-period face check are supplied as standard-library Python programs.

### Extracting a small carrier

Retain a spanning forest of the occupied graph and r non-tree links
whose fundamental cycles have independent windings. The winding map
on the cycle space of this retained subgraph is injective. Prune
isolated vertices and leaves. A connected retained component with
cycle rank one is a cycle. In all other components suppress maximal
degree-two paths, preserving the oriented path lengths and lifted
displacements. The result can have loops and parallel edges. Its
underlying retained site graph had c nonempty components, v vertices,
and total path length q = v+r−c. In particular q ≤ n+r−1 if the
original mask has n high voxels. Every simple circuit of the core has
nonzero winding, by injectivity. Its path-step length is at least L.

For r=1 this proves the bound L, attained by the points (i,i,0).
For r=2, disconnected carriers or cores consisting of two loops
(possibly joined by a path) require total length at least 2L.
The only other core is a theta graph: two vertices and three paths
with the same endpoints. Its three simple circuits each use two
paths, and their total length is twice the total path length. Hence
q ≥ ⌈3L/2⌉. For the witness let p = ⌊L/2⌋. The three paths from
the origin take p steps in directions (1,1,0), (1,−1,0), (−1,1,0).
When L is odd append (0,−1,0) to the second path and (−1,0,0)
to the third. The three paths end at the same residue and have
independent x- and y-windings. In even period all points have the
same parity so there is no high face. In odd period the only high
face links are the two explicitly appended steps: in each diagonal
path x and y both vary without repetition, and across the first and
second path equal x gives the same parameter i, hence a possible
face only when 2i ≡ ±1, i=p. Across the first and third path use
equal y; the last two paths share neither x nor y away from the
origin and the already-counted common endpoint.

## 2. The finite geometric classification

For r=3, more than one component requires total length at least
(5/2)L, by the rank-two bound on lengths and one more nontrivial
cycle. A connected rank-three core has k+2 edges if it has k
vertices. Its minimum degree is three, counting a loop twice, whence
3k ≤ 2(k+2) and k ≤ 4.

Normalize all path lengths by L. For a lifted displacement d in
these units use
$$
  g(d)=\max\{\|d\|_\infty,\|d\|_1/2\}.
$$
Every allowed step has g=1 in voxel units, so a path of normalized
length t has g(d)≤t. In particular a simple circuit with integer
winding w has length at least g(w).

**Short-core classification.** If the total normalized length is
less than 5/2, then the core is K₄. Orient its edges by their
labels, take the star at vertex 0 as tree and write the chord
windings in the order 12, 13, 23. Up to relabelling the four
vertices and signed permutation of the spatial coordinates these
windings are
$$
  W_{12}=(1,0,0),\quad W_{13}=(0,-1,0),\quad
  W_{23}=(-1,-1,-1). \tag{1}
$$

The computation [verify_carrier_orbit.py](verify_carrier_orbit.py)
proves the classification with the following exact steps.

1. Enumerate multisets of k+2 unordered vertex pairs on k=1,...,4,
   including equal endpoints. Keep connected minimum-degree-three
   graphs and quotient by all vertex permutations. There are 15.
   Compute the oriented fundamental cycle matrix Y (path-edges by
   three chords) and the chord coefficients of every simple cycle.
   Every simple cycle is recognized by a connected degree-two edge
   subset, also correctly handling loops and parallel pairs.
2. Each fundamental winding W_i is integer, satisfies g(W_i)<5/2,
   and the three rows are independent. Enumerate all such triples:
   each component lies in [−2,2] and the integer L¹ norm is at most
   4. It suffices to sort the absolute entries of W₁ decreasingly
   and take them nonnegative, by cube symmetry. A candidate is
   impossible if a single simple cycle or a half-integral packing
   of simple cycles already forces length ≥5/2. A packing uses
   coefficients in {0,1/2,1} with total incidence ≤1 on each edge;
   maximal packings suffice.
3. For each remaining candidate test balanced half-integral vector
   flows. Given F_i in (1/2)Z³, put f_e=Σ_iY_{ei}F_i. Require that
   the sum of the two largest absolute coordinates of every f_e
   is at most one. Then f_e dot d_e ≤ t_e holds for each path,
   since this sum is the maximum of f_e dot s over the allowed
   unit steps s. Therefore
   $$
        \sum_e t_e \ \ge\ \sum_e f_e\mathbin{\cdot}d_e
                    \ =\ \sum_i F_i\mathbin{\cdot}W_i .
   $$
   Each chord row of Y is a coordinate vector, so each F_i can
   be enumerated from the same small polar set, in doubled
   integer units. No LP solver, floating-point geometry or claim
   about completeness of dual flows is needed: a single feasible
   flow achieving at least 5/2 excludes a candidate.
4. Only 30 normalized K₄ triples survive these tests. Direct
   enumeration of vertex relabellings and signed spatial
   permutations of (1), recomputing the fundamental windings,
   gives an orbit of size 192 containing all 30. This inclusion
   suffices; the checker does not infer feasibility of other
   triples from failed tests.

See the [fixed output](carrier-orbit-check.txt). Steps 1–4 certify
only a small abstract list; they do not sample voxel masks or
assume a period-dependent numerical search is exhaustive.

## 3. Lower bound and the mod-four correction

In the exceptional K₄ class the three triangles 012, 013, 123
wind respectively along +x, −y, −z in those orders. Their lengths
in voxel units are at least L. The fourth triangle, 023, winds
as (−1,−1,−1) and has length at least ⌈3L/2⌉. Each of the
six paths occurs exactly twice among these four triangles. Thus
q ≥ ⌈9L/4⌉. Any excluded core already costs at least (5/2)L,
which suffices for the same bound. Since q ≤ n+2 this gives
the claimed bound without the indicator.

Suppose L=4m+3 and q=(9L+1)/4. Then the three axial triangles
must each have length exactly L and the diagonal triangle exactly
(3L+1)/2, because the sum of those four integer lower bounds is
2q. Write a,d,e for the lengths of paths 01, 12, 13. The
unit-winding triangles force every step on these shared paths
to use both of their prescribed coordinate signs. Consequently
their displacements are (a,−a,0), (d,0,−d), (0,−e,e).
Write b,c,f for the lengths of paths 02, 03, 23. They occur in
one axial triangle each. The signed axial components are
−b in x, c in y, and −f in z. Closing the three axial triangles
gives b+a+d=L, c+a+e=L and f+d+e=L. The other coordinate
components of these paths are respectively (−a,−d), (a,e)
and (−d,−e), by the same triangle displacements. Each path's
L¹ displacement is thus exactly L. Since a step changes at
most two coordinates, b,c,f are each at least (L+1)/2, so
their sum exceeds (3L+1)/2. This contradicts the required
length of triangle 023.

The case of a longer core cannot evade the correction: the tested
candidate length (9L+1)/4 is strictly less than (5/2)L for L≥3.
This proves the sharpened lower bound for every L≡3.

## 4. Explicit equality witnesses

The following lists lifted branch positions p₁,p₂,p₃, with p₀=0,
period L=4m+r. On each oriented path ab set its displacement to
p_b−p_a + L W_ab, taking W=0 on the three star edges and (1)
on the other three. The last column gives the sum of path
lengths in voxel units.

| r | p₁ | p₂ | p₃ | q |
|---:|:---|:---|:---|---:|
| 0 | (m,−m,0) | (−2m,−m,−m) | (m,2m,m) | 9m |
| 1 | (m,−m,0) | (−2m,−m,−m) | (m,2m+1,m) | 9m+3 |
| 2 | (m+1,−m−1,0) | (−2m−1,−m−1,−m) | (m+1,2m,m+1) | 9m+5 |
| 3 | (m+1,−m−1,0) | (−2m−1,−m−1,−m−1) | (m+1,2m+2,m) | 9m+8 |

For an integer displacement x, a shortest allowed path has
max(∥x∥∞,⌈∥x∥₁/2⌉) steps. Here is a direct construction.
Order the coordinate magnitudes A≥B≥C. If A≥B+C, use
B and C paired steps together with the dominant coordinate,
then complete its unused displacement. Two unused dominant
steps can be replaced by a pair of opposite-sign transverse
diagonals with the same dominant sign. If A<B+C and the
sum is odd, first take one axial step in the dominant
direction. The remaining magnitudes satisfy the triangle
inequalities and have even sum. Pair them in amounts
(A+B−C)/2, (A+C−B)/2, (B+C−A)/2. Apply the desired
signs. In all cases an even total coordinate sum permits
using diagonal steps only. The tables use this construction;
[the witness generator](minimal_carriers.py) specifies its
deterministic ordering.

The union of the laid paths has at most q−2 sites: four
branch vertices and q−6 interior sites before coincidences.
At L=2 the zero-length path 12 instead identifies two
branch sites, giving the same count. Even if paths met
elsewhere their three specified closed walks would still
have independent windings, so the lower bound also shows
the union in fact has exactly q−2 sites.

Even L permits consistent parity, and the witness then has
no faces. For the odd families, the [symbolic face checker](verify_odd_carrier_faces.py)
proves there are at most three physical face links at every
odd L≥5. In detail it writes each path as 11 or 13 lifted
straight blocks in total, whose starts and lengths are affine
in m and whose directions are fixed. On each ordered block
pair, an oriented face link would satisfy
$$
  P_2(m)+jv_2-P_1(m)-iv_1=e_k+(4m+r)z,
  \qquad z\in\{-1,0,1\}^3.
$$
The finite range for z follows from the bound of 2L−2
on differences of endpoint coordinates, itself checked
as an affine inequality for all integer m≥1. The checker
solves the three linear equalities with the integer index
bounds for each pair, shift and axis, and checks that each
solution represents one of three specified links. In the
period-1 residue there are two explicit axial steps and
one additional face at a path crossing; in the period-3
residue all three faces are explicit axial steps. Since a
winding requires at least L face steps in a simple circuit,
fewer than L face links rule it out. Period 3 is checked
directly. These tests do not rely on extrapolating the
finite witness table.

## Reproduction

Run in this directory with Python 3.10 or newer; no packages
are required. The three checked transcripts are
[orbit](carrier-orbit-check.txt),
[symbolic faces](odd-carrier-faces-check.txt), and
[explicit witnesses](minimal-carriers-check.txt).

~~~sh
set -o pipefail
python3 -B verify_carrier_orbit.py | cmp - carrier-orbit-check.txt
python3 -B verify_odd_carrier_faces.py | cmp - odd-carrier-faces-check.txt
python3 -B minimal_carriers.py | cmp - minimal-carriers-check.txt
~~~

The existing [small-period enumeration](minimal-scales.md)
also contains the full rank counts for periods 2 and 3.
The eigenvalue conclusion refers to the fixed geometry,
not to uniform leading coefficients when the period and
contrast tend to their limits simultaneously, stochastic
manufacturing defects, or experimentally observed materials.
