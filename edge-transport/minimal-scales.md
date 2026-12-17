# Minimal coexistence of the three transport scales

Research draft, not peer reviewed. This is a finite/combinatorial supplement to [three contact scales](README.md). It strictly concerns periodic binary **cubic voxels** and uses that theorem only to translate winding ranks into orders of the effective-tensor eigenvalues.

Write $(r_F,r_E,r_V)$ for the dimensions of the winding-vector spans in the high 6-, 18- and 26-neighbour lattice graphs. We keep physical lifted displacements across the seam. The 18-neighbour graph has the same winding span as the graph with high faces and alternating edges. The number $r_V$ is a control: vertex contacts in $r_V$ do **not** add a square-root eigenvalue. A mask exhibits one eigenvalue of each of orders $1,\sqrt\eta,\eta$ precisely when $(r_F,r_E)=(1,2)$.

## 1. An exact extremum for every period

**The smallest cell period admitting all three orders is $L=3$. For each $L\ge3$, the minimum number of high voxels in such a cell is $2L-1$.**

**Lower bound.** Decompose a contributing face-closed walk in the quotient into simple closed walks, preserving the sum of physical winding vectors. Choose one with nonzero winding; its length $q$ is at most the number of high sites. If $q\ge2L$ there is nothing to show. Otherwise the winding must be $\pm L e_i$ for some axis $i$, since each face step has $\ell^1$ length one. Thus $q=L+2m$. The edge winding span has dimension at least two, so some edge-closed walk winds in a transverse coordinate $j\ne i$. It visits every one of the $L$ coordinate-$j$ layers: a lifted edge step changes that coordinate by at most one. The face cycle visits at most $m+1$ of those layers, since it makes an equal number of positive and negative steps in $j$, at most $m$ of each. Covering the other layers uses at least $L-(m+1)$ extra high voxels if this number is positive. Adding to $q$ gives at least $2L-1$.

**Witness.** Take the $L$ sites $(0,0,z)$ for $0\le z<L$ and the $L-2$ sites $(0,y,1)$ for $1\le y\le L-2$, plus one final site $(0,L-1,0)$. The face graph winds in $z$ only. The last two sites on the $y$ route meet along a lattice edge but not a face, and this single alternating contact closes a $y$ winding. There is no $x$ winding. The reduced network has exactly that one cost in direction $e_y$: the high face-connected assignments give its two ends a difference $L$, so $G(e_y)=L^2/L^3=1/L$. The region is not assumed rotationally symmetric.

**Exclude period two.** Every high face adjacency in period two gives a winding along that axis, since its two physical links are retained across the period. If the face span has dimension one, take its axis to be $x$. The two slices of fixed $x$ are independent sets in the planar 2×2 face graph, and share a planar site because there is an $x$ face link. In each slice the only possible second site is the common site's diagonal opposite. A cross-slice edge cannot have a single transverse shift: such a pair would require two planar sites sharing a face, opposite to these slice possibilities. Thus either there is no transverse edge winding, or two diagonal-opposite sites in one slice contribute both transverse axes (by independent signs on their physical link displacements). The edge rank is one or three, never two. Period one is trivial.

**Related lower bound for pure face rank.** The minimum number of high sites to have $r\ge1$ independent face windings is $r(L-1)+1$, for $L\ge2$. Lift a spanning tree in each quotient component and let its width in a coordinate be the range of the lifted tree positions in that coordinate. The sum of all coordinate widths in that tree is at most its number of edges (the width in a coordinate is at most the number of tree edges in that axis). A non-tree face link with a nonzero winding entry in some coordinate requires width at least $L-1$ in that coordinate for the same tree. There must be at least $r$ such tree–coordinate pairs for rank $r$. Summing, and using at least one component, gives the lower bound. Take $r$ axial lines through one high site for equality.

## 2. Full finite enumeration and a stronger misleading-vertex example

The exact [side-3 table](rank-3-all.txt) includes all $2^{27}=134\,217\,728$ masks organized by $(r_F,r_E,r_V)$ and number of high sites. All twenty nondecreasing triples in $\{0,1,2,3\}^3$ occur. Each weight slice sums to $\binom{27}{n}$. In particular:

| Rank triple | Count at period 3 (all phase fractions) | Minimum high sites | Count at that minimum |
|---|---:|---:|---:|
| $(1,2,2)$ | 707,094 | 5 | 2,106 |
| $(1,2,3)$ | 324,648 | 6 | 5,184 |

A six-site example with ranks $(1,2,3)$ is
$$
 (0,0,1), (0,1,1), (0,1,2), (0,2,1), (1,0,0), (2,0,0).
$$
Here the face span is the $y$ axis, the edge span adds $x$, and the 26-neighbour span misleadingly adds $z$. Its exact reduced coefficient in $x$ is $1/6$. This is stronger than a point-contact-only cartoon: one and the same tensor has a finite positive eigenvalue, a square-root eigenvalue, and one order-$\eta$ eigenvalue despite the largest neighbourhood winding along three independent directions.

The minimum of six for this triple also follows without exhaustivity. If there are only five high voxels and a face winding, there is a simple face cycle of length at most five. If it has length five, its winding has just one axial coordinate and the cycle makes exactly one cancelling pair of steps (in the same or a transverse axis). Its occupied positions cannot cover all three coordinate slices in two perpendicular directions; there is no remaining high voxel. If the cycle has length three it is an axial line and only two high sites are left. For the vertex graph to wind in two independent transverse directions, both perpendicular coordinate projections must cover all three slices. The two extra sites must project to a pair of nonzero mutually opposite points in $(\mathbb Z/3)^2$ with both coordinates nonzero. In this case the projected displacements between any of the three possible transverse positions belong to a single line: the sign of each step is fixed by its modulo-three change, so the steps are parallel to the same diagonal. The transverse winding rank is at most one. Thus $r_V=3$ is impossible with five.

## Reproduce

```sh
g++ -O3 -std=c++20 -fopenmp rank_enumeration.cpp -o rank_enumeration
./rank_enumeration 2 0 256 2 1 > rank-2.txt
./rank_enumeration 3 0 134217728 3 1 > rank-3-all.txt
./rank_enumeration 3 0 134217728 3 2 | cmp - rank-3-all.txt
python3 -B rank_checks.py
```

The last command uses the existing standard-library contact checker. The C++ scan runs each mask with and without pre-seeding by straight axial loops and compares the resulting rank triples. The optional second pass compares every mask with a displacement-carrying union-find that constructs cycles from oriented graph links instead; its full output was identical. The Python check verifies the counts by weight and independently tests the winding of the least mask in every nonempty row using an incidence-rank increment, not the C++ lift routine. The coefficient examples are exact graph computations. Whole-cell random occurrence, critical percolation thresholds and materials performance are outside the claim.
