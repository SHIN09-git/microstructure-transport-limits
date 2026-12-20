# Smooth disjoint interfaces with matching normal measures and all-load membrane separation

Research note, author checked, not peer reviewed. This strengthens the [matched-normal membrane counterexamples](../matched-normal-histogram-surface-membranes/README.md): both media below have **smooth embedded pairwise disjoint interfaces**, without edge slips, crossing lines, corners, or flat sheets that intersect. Their phase volume and entire area-weighted normal measure agree exactly. With identical positive bulk elasticity in the two phases their classical bulk tensors agree exactly too. Yet one high-membrane energy grows linearly in λ for **every nonzero macroscopic symmetric strain** while the other is bounded. This is the stated surface membrane model only, not a bending, residual stress, processing, or laboratory result.

## 1. Smooth periodic carriers and compact replacements

In the unit three-torus take nine disjoint straight primitive closed geodesics, with integer directions
```
e_1,e_2,e_3,  e_i+e_j, e_i−e_j   (1≤i<j≤3).
```
The unit directions are n_i and lengths ℓ_i are 1 or sqrt(2). To make disjointness explicit, choose rational translates p_i=(i,i²,i³)/1009 for i=1,…,9 in the order axes, then the lexicographic pairs with plus before minus. For each pair, the cross product of directions dotted with p_i−p_j is not an integer (the exact script checks the residue; primitivity of that normal is not needed for this sufficient condition). Hence the two lines have distance at least 1/(2·1009), by taking the same dot product with any difference of lifted points and using the cross-product norm ≤2. Choose a common radius r=1/(1000·1009), leaving disjoint collars. Each periodic tube has a trivial product normal collar along its straight axis: primitive direction gives the stated period, and distinct parallel lattice lifts have separation |z×v|/|v|≥1/sqrt(2) when z is not parallel to the integer direction v. Thus the chosen collars cannot meet an alternative lift of the same carrier.

Choose a fixed smooth rotational cap of radius r whose joining collar is exactly cylindrical and whose far tip is spherical in a neighborhood of the pole. One construction at radius one uses a smooth cutoff χ(s) increasing from 0 near s=0 to 1 by s=1/2, and radius `1−χ(s)+χ(s) sqrt(1−s²)` for 0≤s<1, then scale by r. Joining two mirrored copies directly at their cylindrical collars forms one compact **cap-pair body**, of volume and normal surface measure exactly the sum of the two caps. The pieces are smooth at the joins and poles. Joining those same caps with an extra straight cylinder of prescribed length l instead forms a closed **capsule**, of volume and area-normal measure equal to the cap-pair body plus that cylinder side (artificial join disks are not actual interfaces).

- In A, use each of the nine closed radius-r periodic tubes and add 64 compact cap-pair bodies aligned with each direction.
- In B, replace each periodic carrier by 64 compact capped cylinders, aligned with its direction, each of extra straight-cylinder length ℓ_i/64.

Place the 576 compact objects in distinct grid cells of a 10³ grid, centered at coordinates with denominator 20. In either model each centered object fits in a ball of radius at most `sqrt(2)/128+2r<1/20`. In A its cap-pair bodies have radius at most 2r, and are separated from the carrier lines: for each line choose a coordinate perpendicular to its direction (one coordinate is zero in every direction). Its translate in that coordinate has denominator 1009 with nonzero residue, hence differs modulo one from any grid-center coordinate of denominator 20 by at least 1/(20·1009). This exceeds 3r and leaves collars. Thus all smooth interfaces are genuinely disjoint. This uses A's compact cap-pair radius 2r, not the larger B capsule bound.

The cylinder sides of the 64 B capsules per direction have total length exactly ℓ_i, hence precisely the same oriented normal-area measure as the corresponding periodic tube: the normals sweep the same circle with constant area per length. Their cylinder volumes also match. The cap additions match those of A one for one. Consequently total phase volume and `∫_Γ f(ν) dA` for **every** integrable function of the signed normal ν coincide exactly. Caps of a given axis class have identical shapes and counts, and the axial and face-diagonal unit directions and lengths each form complete symmetry orbits; in particular their common *normal-area measure* has cubic symmetry. We do not assert that the translated microstructures are themselves cubic-invariant.

## 2. Exact leading membrane tensor

Use the membrane cell energy and trace conventions of the preceding note. On a periodic circular tube with axis n, both the axial n and the circumferential tangent belong to the surface tangent plane. For every fixed angular coordinate the axial circle is a closed geodesic of period ℓ. The average axial membrane strain along it is exactly `n·E n`, by periodicity of the axial displacement correction. Jensen and the Frobenius bound by this squared entry give at least `2πrℓ (n·E n)²` for that tube. Compact bodies contribute nonnegative energy. This lower uses the entire winding circle, not any local stiffness estimate.

It is matched at leading order. Near each carrier write x=s n+y in its tubular product coordinate (up to a fixed translate), with y⊥n and periodic axial s. Use a radial cutoff, equal to one near the interface, multiplying the following affine correction in the transverse coordinate:
```
w(y)=−E y−n [ (E n)·y ].
```
On the surface the derivative of the full displacement in the axial direction is E n. For a unit circumferential tangent t its derivative is −n[(E n)·t]. Thus the circumferential membrane strain and the mixed membrane strain both vanish, leaving only the axial entry n·E n. This w is periodic in the axial circle and well defined in its disjoint collar. On compact surfaces, cancel the full affine displacement locally via the ordinary cutoff construction. Bulk costs of these trials are bounded by C|E|² (independent of λ). Therefore
```
W_A(E) = λ (2πr) Σ_i ℓ_i (n_i·E n_i)² + O(|E|²),
W_B(E) ≤ C |E|².
```
For these directions the sum without the ℓ_i weights is at least |E|². Indeed the coordinate axes contribute ∑E_ii², and for each i<j the pair of ± face diagonals contributes `(E_ii+E_jj)²/2+2E_ij²`. Since ℓ_i≥1, the separation holds for every nonzero E with a uniform lower coefficient 2πr. Physical voids with a valid trace energy can also use the same interface trials and winding lower, but only the full-solid identical-bulk construction asserts equal classical elastic tensors.

## Replay

Run `python3 check.py | cmp - replay.txt`. It verifies exact modular disjointness of the rational carriers, the rational packing/collar bounds and matrix square identities. Smoothing, exact area-measure matching and membrane asymptotics are proved in the text rather than estimated using mesh sampling.
