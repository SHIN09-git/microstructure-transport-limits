# Identical porosity and interface-normal histograms do not bound membrane-stiffened elasticity

Research note, author checked, not peer reviewed. Surface elasticity augments the bulk response of nanoporous materials; see [Zheng et al.'s spherical-pore model with tensile and bending rigidity](https://doi.org/10.1038/s41598-025-28867-w) and [Gurtin–Murdoch surface theory](https://doi.org/10.1007/BF00261375). Here we isolate an ideal **nonnegative membrane strain penalty** with no bending term, residual tension, edge elasticity, plasticity, or experiment. We construct explicit periodic media with exactly the same porosity, surface area, and **entire area-weighted interface-normal distribution** whose response has different orders as the membrane modulus grows. This does not contradict a spherical-pore computation; the interfaces' winding is different and is not contained in the normal histogram.

Let Γ be a piecewise planar interface in the unit periodic cell and P its tangential projection on each face. With prescribed macroscopic symmetric strain E define the normalized quadratic cell energy
```
W_(Γ,λ)(E)=inf_w [ ∫ Q_bulk(E+e(w)) + λ∫_Γ |P(E+e(w))P|² dA ],
```
over periodic correctors with tangential strain traces in L²; surface derivatives are taken from the common displacement traces on each face. In the full two-phase variant take **the same uniformly positive bulk tensor in both phases** (only the common interface carries the extra membrane). Then all classical bulk elastic responses at λ=0 match exactly, not merely in one direction. One may also use actual voids and integrate bulk only over solid for the first construction, if the solid displacement has the stated face traces. On the pore interpretation only the geometry and the membrane leading-order comparison are claimed matched, not the λ=0 bulk tensors. The surface energy is per unit cell with the stated convention and λ an ideal membrane stiffness.

## 1. Nonintersecting interfaces: a fixed tangential strain

Choose m=64 (any sufficiently large even m works). In medium A take a single pore slab 0<x_1<1/m, and 2m² closed rectangular pores of side lengths (1/m,1/(2m),1/m) plus 2m² with the last two axes exchanged. Keep every box strictly away from the slab and all other boxes. In medium B take 3m² closed cubic pores of edge 1/m. A constructive packing is the grid of side-2/m cells in each coordinate, placing each box at a different cell center. In A skip the entire first grid layer in x_1; at m=64 the remaining capacity is 31·32²>4m². The margin from each box to its enclosing grid cell boundary is at least 1/(2m); the slab is strictly disjoint. Use the same phase-label convention and outward pore normals in both.

The pore volumes are
```
A: 1/m + (4m²)/(2m³) = 3/m,   B: (3m²)/m³ = 3/m.
```
For the signed face-normal distribution, both media have area exactly 3 at **each** of +e_i and −e_i, i=1,2,3; the total area is 18. For A the sum of the two opposite x_1 face areas is 2 from the slab plus 4 from the small boxes; the x_2 and x_3 opposite sums are each 4+2 from the two box families. B gives `2(3m²)/m²=6` for each opposite pair. Edges have zero surface area; matching the full normal distribution therefore also matches all integrals of functions of the normal, not merely its quadratic moment tensor.

Take E=e_2⊗e_2. Each flat slab face is a full periodic (x_2,x_3) torus. On it the mean tangential strain component is 1, because the trace of w is periodic in x_2 and the tangential derivative integrates to zero. Jensen's inequality gives at least one unit of membrane energy per face, so W_A≥2λ. For an upper bound choose a smooth local cutoff for each small-box surface, identically one on its neighborhood and supported inside its distinct padded grid cell, and set w=−E(x−x_j) times that cutoff there, summing over boxes. On those surfaces the displacement plus affine loading is locally constant, so their membrane term is exactly zero. The two slab faces remain at the affine strain, and the bulk energy of these cutoffs is bounded independently of λ. Thus
```
2λ ≤ W_A(E) ≤ 2λ+C,      W_B(E) ≤ C.
```
For B use the same cutoffs around every cube to eliminate its whole membrane term. The coating stresses remain modeled as an ideal continuum penalty on faces; these constructions do not specify manufacture or edge reinforcement.

## 2. Ideal intersecting sheets: separation for every imposed strain

A separate full-solid two-phase example admits polyhedral crossings, membrane sheet strains counted facewise, and a common H¹ displacement throughout the periodic bulk. Take A to have phase given by the parity (odd number) of memberships in the three coordinate slabs centered at the periodic coordinate origin with the same thickness t∈(0,1/2). Its face-interface set, up to the crossing lines of zero area, contains the six full coordinate tori; each plane sheet uses the common surface displacement trace through its intersections. Interpret the energy on this geometry **explicitly** with each full plane trace H¹ tangentially, not with independent edge slips.

The phase volume is `3t−6t²+4t³`; select its unique t∈(0,1/2) giving 1/m. Take B as m² compact cubes of edge 1/m. At m=64 place them in a 16³ centered regular array to give cubic symmetry in both constructions here. Both volumes are 1/m. Their area distributions match at one unit for each signed coordinate normal (on each pair of opposite A planes the phase-side normals have equal and opposite counts point-by-point in their corresponding transverse coordinates). Total area is 6.

For any symmetric E, periodic averaging on the two faces of normal axis i gives lower coefficient `2 |P_i E P_i|²`. Summing over i yields
```
W_A(E) ≥ 2λ Σ_i |P_i E P_i|² ≥ 2λ |E|².
```
Precisely, the left sum of squared projections is |E|²+∑_i E_ii²: diagonals are counted twice and off-diagonal entries once with their Frobenius multiplicity. The compact-cube cutoffs give `W_B(E)≤C |E|²` uniformly in λ. This multiple-sheet idealization is not a claim that the corners or crossing lines are regular physical interfaces, and the first example avoids crossings entirely. Both results express the role of global sheet connectivity in a membrane penalty, not a claim about surface bending in the cited nanopore material.

## Replay

Run `python3 check.py | cmp - replay.txt`. The rational checks verify the independent packings, exact normal masses and porosities in the nonintersecting case, plus the parity polynomial and Frobenius count for the crossing sheet example. The energy comparisons use the written periodic trace and cutoff arguments, not a finite-element estimate.
