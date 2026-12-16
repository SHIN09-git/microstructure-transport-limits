# What is lost when a microstructure becomes a table?

[Overview](../README.md) · [Research map](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## 1. Specify the target and the observation

Tile space periodically with a binary cell of side $L$. A unit pixel or voxel is filled by one of two scalar phases, of conductivity $1$ or $\eta=1/c>0$. For a unit direction $e$, write

$$
 k_e(X)=e^\top K_X e
 =\min_{\phi\ \mathrm{periodic}}\frac{1}{L^d}
 \int_{[0,L]^d}\sigma_X(x)|e+\nabla\phi(x)|^2\,dx.
$$

This is the periodic continuum problem. A graph of face neighbours will encode topology, not the field equation. Signed coordinate permutations force the effective tensor of each nominal cubic cell to be scalar. For a nonsymmetric edit use the same direction in both cells, not an assumed scalar conductivity.

For an ordered tuple $r=(r_1,\ldots,r_j)$ let $P_X^r$ be the distribution of the word $(X(z+r_1),\ldots,X(z+r_j))$ for **one** uniform origin $z$. The global observation $T_m(X)$ contains all such distributions with $j\le m$. Define

$$
 D_m(X,Y)=\max_{j\le m,\ r}\frac12
   \sum_{w\in\{0,1\}^j}|P_X^r(w)-P_Y^r(w)|.
$$

Positions retain orientation but not the absolute origin. The metric is neither the relative change in each rare word nor a distance between the full images. Integer offsets suffice here: conditioning a continuously uniform origin on its fractional part gives a common mixture of integer tuples, and total variation is convex. An exact label at a specified coordinate is a different kind of observation.

## 2. A finite witness with equal cut sizes

In the [M3 construction](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/combined-cubic/README.md) set $L=256$. Each mask has $2^{23}$ high voxels. On the $x=128$ seam both have a central high site. The other four sites are $(y,z)=(\pm64,\pm64)$ in A and $(\pm8,\pm8)$ in B, with independent signs. The other two axes repeat this rule. The 24 positions just listed as changing are the entire symmetric difference; all the channels behind them were already present.

**Statistics.** Couple the two masks at the same origin. With $s$ differing labels, at most $js$ origins can yield different words, so $D_m\le ms/L^3$. For M3 there is no slack for $m=6,8$. For example choose the eight offsets

```text
(0,2,5) (1,0,6) (2,7,1) (3,4,7) (5,6,0) (6,8,4) (7,1,8) (8,5,2)
```

Subtract each offset from each changed site modulo 256. This gives 192 distinct origins. On these origins the words in A and B have disjoint supports. All other starts cancel. Therefore $D_8=192/256^3=3/262144$; likewise $D_6=144/256^3=9/1048576$. The [small checker](check.py) counts these words directly and tests that they avoid the editable slots.

**Topology.** Use undirected edges between face-sharing voxels of one phase, including across periodic boundaries. For each axis remove as few edges as possible to destroy **every** closed walk with nonzero winding in that axis, including oblique and multiple windings. The minimum is 5 for the high phase and 17,455 for the low phase, in each graph along each axis. These are cardinalities, not identical sets of edges or equal hydraulic radii. Each phase is one component with unit windings in all three directions.

The high phase has five disjoint winding paths and a five-edge cut at a seam. For the low phase a feasible flow across a half-period strip gives disjoint paths after integer decomposition; reflecting and reversing the paths closes them. A cut in the larger strip blocks every axial crossing even after periodic lifting. The [stored witnesses and lift argument](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/combined-cubic/README.md) are both needed: a solver's reported flow value alone would not certify this definition of winding.

## 3. Turn geometry into a conductivity bound

For $d=3$ and $e=e_x$ use a voltage $U$ that gains one unit per axial period and is periodic transversely. Let $q_j$ be disjoint periodic divergence-free currents, each carrying unit flux through an axial section. Then

$$
 \frac1L\sum_j\frac{1}{R_j}\le k_e\le
 \frac1L\int \sigma|\nabla U|^2,
 \qquad R_j=\int |q_j|^2/\sigma .
$$

The upper bound uses the trial field $L\nabla U$. For each current, periodic integration by parts gives $\int q_j\cdot\nabla U=1$. Weighted Cauchy–Schwarz on its support gives voltage energy at least $1/R_j$ there. Add over disjoint supports, then minimize. No two-dimensional reciprocal identity enters this step.

In A a trial current can spread out from each of four throats. At signed distance $t$ from the seam, take half-width $w=\min(27.5,\max(0.5,|t|))$. Within one square tube, in transverse coordinates $y,z$ relative to its center, use

$$
 q=\frac{(1,w'y/w,w'z/w)}{4w^2}.
$$

The axial decrease in density cancels the transverse divergence. The current is tangent to the moving walls, and its normal component matches at slope changes. In B the voltage instead drops slowly along the thin conducting wires and rapidly across the low phase where the wider channels are blocked.

For the sharp numbers below the [full calculation](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/combined-cubic/README.md) mixes each trial with a uniform field. If their energies are $a,b$ and their weighted cross term is $p$, minimize $t^2a+2t(1-t)p+(1-t)^2b$. The minimum is $(ab-p^2)/(a+b-2p)$. In the nominal B calculation, with energy scaled by $c$, **$p=1+5(c-1)/L^2$**, not 1. At $c=10^6$ this yields

$$
 k_A\ge\frac{1008679151}{174421505738},\qquad
 k_B\le\frac{29159480330933588459687023}{276495182300651833655296000000}.
$$

Their quotient exceeds 54.83. This is a bound, not an estimate of the exact quotient. Unmixed fields alone do not certify that particular rounding. The same geometry gives lower bounds of 1.60, 6.46 and 32.21 at contrasts 2,000, 10,000 and 100,000 respectively.

## 4. Convert separation into a prediction limit

If the same report is compatible with A and B, any deterministic positive answer $p$ incurs worst multiplicative loss at least

$$
 \max(k_A/p,\ p/k_B)\ \ge\ \sqrt{k_A/k_B}.
$$

For M3 let the reported table be $T_8(A)$ itself. Allow a total-variation radius $3/262144$ around the report, uniformly over the tuples. Both A and B are feasible, even with exact fractions, phase connectivity and winding-cut sizes. This gives a worst factor **greater than 7.40**. It uses the **full** distance and a realizable report. It does not assume that averaging two tables always gives the table of a physical mask.

A different pair, [M2](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/finite-transport-paper/realizable-midpoints.md), admits a third actual half-high, cubic, connected mask whose table is exactly $3/65536$ from each endpoint. At contrast $10^6$ the endpoints differ by a factor greater than 1,192, hence a worst factor above 34.52 at that radius. The M2 cuts differ. Its midpoint is **not** a matched-cut witness for M3.

## 5. Separate changes in the sample from changes in the report

The [M3 perturbation family](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/combined-cubic/tolerance.md) specifies which wall voxels may change, where funnel edges may be chipped, and where wires may thicken. The apertures and protected paths cannot be removed. With independent choices in these slots:

- Both phases remain connected with the same winding-cut sizes. Bounds follow from fixed inner and outer masks.
- The same-direction conductivity ratio remains greater than **38.48** at contrast $10^6$. Conductivity is monotone under inclusion of the high phase; test the least favorable lower and upper masks separately.
- If the cells disagree at $q$ extra slots, $D_8\le8(24+q)/256^3$. Thus $q\le185$ suffices for $D_8<10^{-4}$. This sufficient count is not a necessary limit. Fractions and isotropy need not be preserved.

With common edits the witness in Section 2 stays clear of every editable site, so the exact distance is unchanged. A shared, balanced, symmetry-preserving subfamily has $2^{253}$ switch settings. The all-on setting changes 24,288 labels per cell, at matching positions. This count is not a budget for unrelated defects.

## 6. What registered measurements buy

The [new two-budget test](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/registered-probes/README.md) reads the seam, verifies a central path, and inspects narrowed channels or wire collars and a thin slab. At contrast $10^6$ it returns a directional interval $[l,u]$ or abstains. Every label needed for the field bounds is checked, or the material is charged at the unfavorable coefficient. Thus on acceptance arbitrary completions of the unread region are allowed.

| Distinct labels per cell | A count | B count | A width $u/l$ | B width $u/l$ | Separation $l_A/u_B$ |
|:--|--:|--:|--:|--:|--:|
| <1% | 167,159 | 153,046 | <3.659 | <3.162 | >11.33 |
| <3% | 455,719 | 480,181 | <2.537 | <1.976 | >26.15 |

Both budgets pass for all allowed independent edits. Full masks are used in the test harness, not passed to the point reader. Coordinates, direction and candidate seam geometry are given. Unflagged label errors, registration cost, locating unknown features and blind population performance are not covered.

An interval of width $u/l$ gives a point estimate $\sqrt{lu}$ with worst multiplicative loss at most $\sqrt{u/l}$. For accepted 3% tests this is **below 1.60**. This does not contradict the 7.40 lower bound: the input has changed. If membership in just the two nominal templates were promised, even one carefully chosen label could identify the template. Extra readings certify bounds without trusting such membership; no optimality is claimed for these budgets.

The [older detector](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/probe-certificates/probes.md) gives tighter individual intervals on pristine M3 cells but can abstain after an allowed edit. It is a separate procedure, not a guarantee of width below two for the full edit envelope.
