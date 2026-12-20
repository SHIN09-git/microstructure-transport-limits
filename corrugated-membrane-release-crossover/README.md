# Shallow corrugation releases a winding membrane: the λ ε² crossover

Research note, author checked, not peer reviewed. The [smooth carrier construction](../smooth-matched-membrane-winding/README.md) gives a positive membrane modulus from **straight** winding lines. Topological winding alone is not sufficient. We show that two winding graph interfaces with unchanged homology, phase volume, and arbitrarily small smooth corrugation lose their linear-in-λ response in a fixed strain. The exact crossover order is the smaller of λ and ε^(-2). This is the same ideal small-strain membrane-only model with uniformly positive bulk elasticity, not a buckling, bending, residual-stress, finite-strain, or manufacture claim.

Fix a nonconstant smooth periodic F on the x circle, a small ε≥0, and write f=ε F on the three-torus x,y,z. Let the two interfaces be the graphs
```
z=f(x),      z=1/2+f(x)       (mod 1),
```
and take the phase between them. The phase has volume 1/2 for all ε and each interface has the same two winding generators as a flat coordinate torus. They remain smooth and disjoint, and converge to flat in any fixed C^k as ε→0. Their normal deviations, curvatures and excess total area are respectively O(ε), O(ε), O(ε²). Take E=e_x⊗e_x. For the normalized energy W_(ε,λ)(E) of the first membrane note there are positive uniform constants such that
```
c [1+ (λ^(-1)+ε²)^(-1)] ≤ W_(ε,λ)(E)
                         ≤ C [1+ (λ^(-1)+ε²)^(-1)]
```
for λ>0 and ε sufficiently small, with the flat interpretation at ε=0. At any fixed ε>0 a periodic corrector has exactly zero membrane strain on both interfaces. At ε=0 this is impossible for the same affine strain. In particular convergence of geometry and all the indicated local quantities does **not** give a strain comparison uniform in λ.

## 1. Exact release at nonzero corrugation

Write the full displacement on one graph as v=(x+w_1,w_2,w_3), independent of y, with w chosen globally independent of z so it works on both sheets. A normal-coordinate tangent is g=(1,0,f'), while the second tangent is e_y. The only potential nonzero membrane strain entry is g·∂_x v (up to normalization). Put I_f=∫_0^1 (f')²>0 and choose smooth periodic correctors through
```
w_3' = −f'/I_f,       w_1'= (f')²/I_f −1,       w_2=0.
```
Both derivatives have mean zero, so the correctors can be chosen periodic and mean-zero. They give 1+w_1'+f'w_3'=0 **pointwise**, so all tangential membrane strains vanish. Their bulk energy is O(1+ε^(-2)) because w_1'=O(1) and w_3'=O(ε^(-1)) at fixed F. The trivial w=0 instead costs O(1+λ). Taking the better trial proves the upper inequality, using the comparison `min(λ,ε^(-2))≈(λ^(-1)+ε²)^(-1)`. At ε=0 only the affine trial is required.

## 2. Matching lower from one measured membrane component

For any admissible periodic w let W_j(x,y) denote its component trace on the first graph. For the unit x tangent define its axial membrane component η. From the chain derivative along the graph and the fixed affine E,
```
(1+f'^2) η = 1+∂_x W_1+ f' ∂_x W_3.
```
Integrating over x,y (not the area element), periodicity and integration by parts give
```
1 = ∫ (1+f'^2)η + ∫ f'' W_3 .
```
The first term has absolute value ≤C∥η∥_(L²(Γ)). In the second one may subtract the ambient mean of w_3 because ∫f''=0. The trace estimate is uniform for these graphs: along each vertical period the pointwise value at any z is bounded by the one-dimensional H¹ norm in z, then integrate over x,y. The periodic Korn inequality yields `∥w−mean(w)∥_(H¹)≤C∥e(w)∥₂`. Uniform positivity of the bulk tensor and mean-zero e(w) then give `∥e(w)∥₂≤C W_bulk^(1/2)`, since ∫|E+e(w)|²=|E|²+∫|e(w)|². Thus
```
1 ≤ C [∥η∥_(L²(Γ)) + ε W_bulk^(1/2)]
  ≤ C (λ^(-1)+ε²)^(1/2) [W_bulk+λ W_membrane]^(1/2).
```
These identities hold for admissible weak traces by periodic distributional integration. The bulk baseline bounds the energy below by a positive constant independently of w; combine it with the displayed bound to get the stated lower. In particular no unmodeled slip or edge compliance is used to obtain the finite crossover.

For flat f and positive strain in the x direction, the same identity with f''=0 forces a nonzero mean strain; at fixed ε>0 the geometric (f'∂_x W_3) term can cancel it, at a bulk cost of order ε^(-2). The distinction is a geometric mode of this linear membrane model. Allowing large correctors as ε→0 is appropriate for a quadratic effective modulus interpreted at infinitesimal imposed amplitude; no practical finite load range is implied.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks the exact local cancellation, zero-period derivative means for a rational piecewise-linear slope witness, and the crossover harmonic-mean comparison. The smooth result uses the written trace estimate and smooth F, not that piecewise-linear witness as a manufacturing specification.
