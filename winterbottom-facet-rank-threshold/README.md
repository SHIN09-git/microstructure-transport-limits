# Exact facet-identifiability threshold and a linear certificate for Winterbottom inverses

Analytic note, author self-check. This extends the [attached cubic shape alias](../winterbottom-cubic-attached-shape-alias/README.md) and its public magnetite-table replay. The model assumes exact indexed crystal facet normals, thermodynamic convex equilibrium, and a finite known atlas of possible facet half-spaces. It is not a guarantee that a small facet is resolved by microscopy or a correction to the paper's separate spectroscopic assignment.

## A general feasible-set certificate from observed facets

Let A be a list of all candidate oriented unit normals, each assigned to a known symmetry family G(n). Unknown intrinsic parameters γ_G specify the full Wulff body as the intersection of n·x≤γ_G(n). For cap i, suppose the actual observed *whole convex solid* Q_i is measured in a crystal-axis-registered frame and all its non-substrate facets have normals in A. Coordinate relation is X=a_i x+b_i, with unknown a_i>0 and b_i. Intrinsic cut is n_i·x≥t_i, while its measured bounding plane is n_i·X=l_cut_i. Set s_i=1/a_i and d_i=−b_i/a_i. For each candidate direction compute the support h_Qi(n). Then exact data are equivalent to
```
γ_G(n) = s_i h_Qi(n) + n·d_i     for observed non-substrate facets,
γ_G(n) ≥ s_i h_Qi(n) + n·d_i     for every other n in A,
t_i = s_i l_cut_i + n_i·d_i,      s_i>0.
```
The first equations enforce active non-substrate planes; all remaining half-spaces contain Q_i. Conversely Q_i is itself the intersection of its observed facet half-spaces and the substrate one; any candidate satisfying these constraints both contains it and is contained in it on clipping. The inverse feasible set is thus linear in these variables, even with unknown independent magnifications. A scale gauge and, if needed, a translational energy gauge must be fixed externally or quotiented; a bare inactive energy need not be identifiable from shape. For fixed labels/normals, bounded point-support errors ≤ε can be accommodated by replacing equality with two inequalities of tolerance s_i ε and relaxing the other supporting inequalities by the same amount. Such a relaxed linear feasible set contains the true parameters, if the assumptions hold. Extremizing each linear quantity gives certificate intervals rather than a selected optimizer. This extension does not fix facet labels, labels missing due to resolution, unknown rotations or an incorrect normal atlas.

## One [111] cap: an exact threshold in the two-family cubic model

Write K={|x_i|≤a, Σ|x_i|≤b}, a=γ_100, b=√3 γ_111, and clip by Σx_i≥c. Assume a<b<3a and 0≤c<b. The three positive axial faces and the upper all-positive octahedral face all have positive area: the section Σx=b through the positive cube meets each x_i=a in an open facet edge, and these axial faces persist for some heights immediately below b even after c clipping. The top face also has a nonzero interior. In aligned coordinates y=x−s 1, s=c/3, those four faces give U=a−s, Δ=b−c. The candidate from those faces alone is D={y_i≤U, 0≤Σy_i≤Δ}; by the parameter assumptions 0<Δ<3U.

- If **b+c≥4a**, equivalently Δ≥4U−2s, then D is already the exact cap. This latter inequality and Δ<3U imply s>U/2, so the earlier alias theorem applies. Equality permits a redundant extra half-space touching a contact vertex, not an observed positive-area face. Translating the Wulff origin along [111] while changing a,b,c consistently leaves the attached cap unchanged; the cubic energies are not determined even with absolute image scale.
- If **b+c<4a**, then the negative-coordinate vertex y=(-2U,U,U) of D violates the mixed-sign octahedral inequality with normal (-1,1,1). The true full-dimensional cap is a strict subset of D, so its irredundant facet representation must include at least one non-positive-atlas facet. Such a facet determines the missing one-dimensional freedom. Indeed the first four support equalities leave only the incremental direction δa=δs, δb=3δs, or equivalently change of (intrinsic) γ_111 by √3δa and common center-coordinate change along (1,1,1). An extra negative axial normal has dot product -1 instead of +1 with that direction; a mixed octahedral normal has dot product ±1/√3 instead of √3. Any such facet is transverse to the null direction. In one cap with arbitrary overall magnitude this identifies the intrinsic energy ratio and cut in a chosen scale gauge; no independent absolute energy measurement is implied.

The threshold is an actual face-identifiability criterion for this atlas/range, not simply a fitted aspect-ratio diagnostic.

## What is lost first at the threshold?

Fix U>0 and 0<Δ<3U, and let η=4U−2s−Δ>0 be small. At η=0 all mixed planes except the ones at the three low corners are separated from the cap's other vertices, and the negative cube planes have strict slack (s>U/2). For small η every change is therefore local at one of the three contact corners. To see the exact dimensions use v=(-2U,U,U), z=Σy≥0, p_j=U−y_j≥0 for j=2,3. Near v the excluded part obeys z+2(p_2+p_3)<η. Other constraints remain inactive there except z≥0 and those two coordinate walls; these corner neighborhoods are disjoint. The affine map from (z,p_2,p_3) to y has determinant of magnitude 1. Consequently:
- Each of the three newly exposed {111} triangular faces has true area √3 η²/8. Its vertices relative to v are (η,0,0),(η/2,−η/2,0),(η/2,0,−η/2).
- Each missing corner volume is η³/24, so the total loss is η³/8.
- The exact Hausdorff distance from the alias cap D is √(3/8) η. At v the projection onto the new clipped boundary is the midpoint of the two new vertices at z=0: the unconstrained closest point on the mixed plane would have z<0. The midpoint is feasible for small η. A convex distance function attains its maximum over D at a vertex, and all other old vertices either remain in the cap or are symmetric low corners. Thus the newly identifying signal carries a face whose area vanishes quadratically even though energies could in principle be identified from its exact indexed plane. This does not claim quantitative instrument detection or finite-temperature validity of the shape model.

## Replay

`python3 check.py | cmp - replay.txt` checks the Table 3 threshold signs from public rounded inputs, exact near-threshold vertex geometry, face area squared, volume, and normal-row nullspace by rational arithmetic (irrational normalization is used only for the paper rows).
