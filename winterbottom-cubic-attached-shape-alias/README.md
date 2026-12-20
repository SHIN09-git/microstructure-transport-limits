# A crystallographic Winterbottom alias with the same whole supported particle

Author-self-checked geometry and published-input replay, not an experimental reanalysis. [Tehrani et al., Communications Chemistry 9, 158 (2026)](https://doi.org/10.1038/s42004-026-02008-4), Table 3 and Methods, use independently calculated {100}/{111} surface energies, a measured aspect ratio, and spectroscopy to interpret (111)-oriented magnetite on alumina. Their data-availability statement does not provide the raw per-particle shapes without request. Here we use only published rounded Table 3 parameters; no microscopy/image files or author permission were requested. The alias below concerns what one supported particle’s shape can identify if those energies are *not* known independently. It neither contradicts the independent spectroscopy nor treats the hypothetical SCV termination as experimentally established.

## An exact full-shape degeneracy, not just a misleading top view

In coordinates with Wulff scale fixed, write a=γ_100>0 and b=√3 γ_111>0. The two-family cubic model for an unsupported crystal is
```
K(a,b) = {x: |x_i|≤a, |x_1|+|x_2|+|x_3|≤b}.
```
A [111] supported cap is K∩{Σx_i≥c}, where c=√3 t and t is the intrinsic height of the (111) support plane. For the sign convention of Table 3 with negative effective surface energy, t=−γ*. The measured supported particle is in physical coordinates relative to the substrate: the unsupported Wulff origin is not part of the image.

Let s=c/3, U=a−s>0, Δ=b−3s, and suppose 0<Δ<3U. For **every** s satisfying s≥U/2 and Δ≥4U−2s, the solid cap, after setting y=x−s(1,1,1), is exactly
```
D(U,Δ) = {y_i≤U; 0≤Σ y_i≤Δ}.
```
Necessity in this direction: those inequalities are among the original cube, ++ + and cutting constraints. For sufficiency put z=Σy∈[0,Δ]; y_i≥z−2U. Then each x_i≥s−2U≥−(s+U)=−a. Each one-minus-sign octahedral constraint is bounded by s+4U−z≤3s+Δ=b. Any two-minus-sign inequality is bounded by 2U−s−z≤b under the same assumption, and the all-minus constraint is automatic. All constraints are therefore equivalent in the claimed range.

Consequently two particles with different unsupported Wulff shape and different γ_111/γ_100 can have exactly the same supported solid with the same physical coordinate scale and substrate plane. For an exact rational-coordinate example take U=1, Δ=5/2 and s=4/5 or 1. Then a=9/5 vs 2, b=49/10 vs 11/2, cut c=12/5 vs 3; their centered cut-to-inradius ratios are about 0.770 and 0.866, both below 1. The two solids D(U,Δ) are literally identical in substrate coordinates, including height, facet areas, volume, footprint, and all other view angles of that **same attached specimen**. Their unsupported aspect merely has this one-dimensional parametric ambiguity, not uniform nonidentifiability from every possible differently grown substrate orientation.

The height equals Δ/√3. Substituting p_i=U−y_i shows that volume is [(3U)^3−(3U−Δ)^3]/6. The triangular contact and top areas are √3(3U)²/2 and √3(3U−Δ)²/2, respectively. Thus any fitting based on one shape's size/footprint/topography needs an independent reference to separate the intrinsic surface parameters from the adhesion offset. A single extra **calibrated [001] cap through the Wulff origin** is sufficient in this family when b≥2a: its top view is exactly the square |x_1|,|x_2|≤a, since z=0 can be chosen. With a and the first cap's U and Δ, all three parameters are then explicit. This is a mathematical design condition on a second interface, not a claim that an actual material will realize that cut.

## Replay using the rounded paper table

The script transcribes the seven cases with nonnegative candidate unsupported {100} energy in the 0,450,600,800 K rows; the 0 K SCV gamma_100<0 row is deliberately excluded because the simple centered cube restriction above would be empty. It verifies that the reported gamma* to rounding is approximately sqrt(3/2)·0.42·gamma_100−gamma_111, using the documented 0.42 aspect ratio. It does **not** compute energies from DFT files or refit measured microscopy.

With the paper's rounded {100} SCV / {111} tet1 **450 K** input (a,γ_111,γ*)=(0.285,0.487,−0.340) J/m², the model has s=0.19630..., U=0.08870..., Δ=0.25461..., and lies strictly in the alias regime. Changing s to 0.09 in those same algebraic units, while keeping U,Δ, gives a different cubic Wulff model and effective cut with an exactly identical cap; the replay checks both strict inequalities and translated vertices. This number is a *hypothetical geometry*, not a fit or a competing chemical identification. The authors themselves discuss SCV wetting/shape limitations; this construction is not an experimental correction to those judgments.

Conversely, for this two-family K the **registered** 3D cap can be especially informative if the energy origin and crystal axes are already known. Every unsupported vertex has ||x||_1=min(b,3a): if b<3a a vertex not on the octahedral boundary would have to be a cube corner, which is infeasible; if b≥3a it is simply a cube. Under the eight signed [111] variants the largest directional height of any vertex is ||x||_1/√3. Thus for any c<min(b,3a), all unsupported vertices occur in some cubic copy of a single correctly centered cap. The convex hull of the orbit recovers K exactly. This relies on known Wulff-origin registration, which the full-shape alias shows cannot always be inferred from one specimen. It is also separate from the [smooth uniform coverage](../winterbottom-normal-cover/README.md) assumption.

## Reproduce

`python3 check.py | cmp - replay.txt` independently enumerates all triples of half-space planes and verifies the translated cap polytopes. It uses Python's standard library only. Tolerance is needed for the paper's irrational normalized (111) orientation; the model theorem and rational-coordinate examples do not depend on numerical tolerances.
