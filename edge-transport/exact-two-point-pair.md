# Exact two-point ambiguity on a finite cubic grid

Research draft, not peer reviewed.

Let L≥16 be a multiple of 4. Use the cubic flat torus of side L, and let a=2 if L is not a multiple of 3 and a=3 otherwise. Set b=(L²+a)/3 and t=3L/4. In the transverse grid take disjoint disk-shaped polyominoes A and B of respectively a and b cells: use a horizontal a-cell bar based at (1,1) for A; use a row-major filled rectangle of row width L/2 based at (1,5) for B, leaving the last row partially filled if needed. The closures are disjoint interior disks in a common planar chart of the transverse torus. Let I=[0,t) and J=[t,L) in the x circle. The high region H is

    (I × Bᶜ) ∪ (J × A).

Choose either convention on interfaces (null sets); topology statements below concern regions up to boundary convention or the corresponding regular closed sets. Form K=Hᶜ.

## Geometry and exact statistics

The high volume is t(L²−b)+(L−t)a=L³/2. The two phases are each face-connected: the nonempty transverse complement of an interior filled rectangle with a contiguous partial row is connected, as is the complement of a bar; the opposite-filling slab is a product with a connected disk and attaches on both ends. A gives an x-winding line in H; B gives one in K. Each phase has transverse y and z winding lines within its wider transverse section, by choosing transverse coordinates outside the respective disk's projection.

There is a periodic ambient homeomorphism interchanging H and K. On the x circle use the increasing two-piece linear map interchanging I and J. In a transverse planar chart choose an ambient disk exchange sending A to B and B to A: shrink each in disjoint collared disk neighborhoods, exchange the shrunken disks along an interior arc using a neighborhood of the arc, then expand by the reverse local homeomorphisms. The planar chart and arc can be chosen off the periodic seams. The product maps both slabs and both full phase regions to their counterparts. In particular this is stronger than just matching the presence of percolation. No preservation of Euclidean widths or boundary area is asserted.

For every torus translation h, write f=1_H. Then E[(1−f(x))(1−f(x+h))]=1−2 E[f]+E[f(x)f(x+h)]=E[f(x)f(x+h)]. Both individual marginals are 1/2. Thus the **entire oriented two-point binary distribution** at every h is identical, for continuous translations and (separately) for integer-lattice labels, with no noise or rotation averaging. This does not assert any equality at order three or above. The complement identity for balanced phases is elementary and is not claimed as a new correlation theorem; the result here is the explicit geometry and finite transport bound.

## Certified continuum transport

High and low phase scalar conductivities are respectively 1 and η, 0<η<1. Normalize the imposed affine x field to mean gradient one. For H take the potential constant in I and with slope L/|J|=4 in J. Its periodic corrector is admissible in H¹; the resulting energy is 4[η+(1−η)a/L²], an upper bound for σ_H. For K, B's entire x cylinder is high; on almost every circular line there, Cauchy–Schwarz applied to the imposed potential increment L shows its energy is at least L. Thus σ_K≥b/L². In particular

    σ_K/σ_H ≥ b/[4(η L²+(1−η)a)].

At η=10⁻⁶ the bounds at L=128 and 256 are approximately 677 and 2644, respectively; use the rational transcript below for the exact endpoints. They are bounds for continuum PDE coefficients not discrete conductances or fabricated specimens. A finite-volume check is not used as a surrogate solver.

The **x unweighted winding cuts differ**, and the cut is measured on the six-neighbor high voxel graph. H needs at least a edge-disjoint deletions because every A-coordinate gives a disjoint straight x circuit; the cut crossing from I to J has exactly a edges. In K the corresponding minimum is b. This is a designed contrast in width, not a counterexample under matched cuts, nor a claim of cubic rotational symmetry or comparable conductivity in other directions.

Reproduce: `python3 -B exact_pair_check.py`. The exact-volume identity, polyomino sizes and arithmetic certificates are computed with integer/rational arithmetic. Independent small-grid checks use all discrete offsets, with the general identity proving the complete continuous assertion.
