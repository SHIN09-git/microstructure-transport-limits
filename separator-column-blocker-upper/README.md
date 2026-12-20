# Robust blocked columns give an image-based upper bound under strong affine compression

Analytic note, author self-check. The [affine envelope](../separator-affine-transport-envelope/README.md) gives a through-plane lower bound from straight open columns; the [pore-budget prediction](../separator-affine-spectral-prediction/README.md) uses that lower information. Here a different, directly measurable column observable gives an **upper** bound at strong affine compression, even when winding paths still exist. This is a continuum point-query-of-geometry model and not a segmentation success or a manufactured membrane claim.

## Observable and theorem

Use a periodic three-dimensional unit cell, or a slab with periodic lateral coordinates and ideal plates. The conducting pore liquid has scalar conductivity σ, solid conductivity η with 0≤η≤σ. Let S⁻ be any subset **known to be solid**; unknown voxels need not be labelled. For h<1/2 define the lateral erosion of S⁻ at each z:
     
     S_h = {(x,z): (x+y,z) ∈ S⁻ for almost every y∈[−h,h]^2}.
     
Let (b_h(x)=int_0^1 1_{S_h}(x,z)dz) be its length in each vertical column. Only the histogram of robust solid chord lengths is needed. After an ideal affine thickness factor λ at the same local conductivities, for every β∈(0,1] the through-plane conductivity under an imposed vertical macroscopic gradient is bounded by
     
     K_z(λ) ≤ σ∫ (1−b_h(x)/β)_+² dx
                      + η(1+1/β) + 2σ λ²/h².
     
The same upper bound holds for the open-circuit through conductivity (zero transverse mean current), since that experiment minimizes the vertical load energy over additional transverse applied gradients. For η=0 let β↓0:
     
     K_z(λ) ≤ σ |{x : b_h(x)=0}| + 2σ λ²/h² .
     
The first term is the fraction of columns with no certified h-wide solid blocker. It is an upper estimate, not the fraction of independently confirmed open columns. If every column has such a blocker at a common h, the bound is O(λ²) even in a connected pore network with through winding. When η>0 and b_h≥b_* everywhere, choosing β=b_* removes the first term while keeping the finite-contrast penalty explicit.

## Constructive proof

Let (v(x)=(1−b_h(x)/β)_+) and (g(x,z)=v(x)+1_{S_h}(x,z)/max(b_h(x),β)). Every column has (int_0^1g(x,z)dz=1); 0≤g≤1+1/β. Thus the vertical primitive (phi(x,z)=int_0^z[g(x,s)−1]ds) has endpoints zero and bulk sup norm at most one, without any bound on the horizontal variation of b_h. Average φ horizontally over the uniform square box of radius h. The averaged corrector (psi) has lateral derivatives of magnitude at most 1/h per component, as a difference of translates averaged over the other coordinate. Its vertical field is the corresponding average of g. It is an admissible H¹ corrector for finite β and respects the required plate or periodic boundary conditions.

At a true pore point (x,z), the robust solid indicator (1_{S_h}(x+y,z)) vanishes for a.e. y in the averaging box. This follows directly from erosion and Fubini: for almost every eroded solid point its entire averaging box is solid up to measure zero. Thus in pore the vertical field is only the average of v; its squared integral over pore is bounded by ∫v² over lateral coordinates by Jensen, averaging preservation and dropping the pore indicator on this nonnegative square. In solid (int |1+∂_zpsi|²≤1+1/β) over the whole cell since the averaged g is nonnegative, at most 1+1/β, and its whole-cell integral is one. The horizontal part of the [pulled-back affine energy](../separator-affine-transport-envelope/README.md) is bounded by (2σλ²/h²). This proves the finite-contrast inequality. When η=0, dominated convergence in v² gives the zero-contrast limit; no singular corrector has to be inserted directly.

## Consequences and limits

* A certified robust blocker uses horizontal neighborhood information, not just the porosity of a column averaged from grayscale, and blocks straight paths but does not imply disconnection of the pore.
* Let H be the straight-column lower marker from the earlier result. If the no-robust-blocker area exceeds H/σ by at most (C h^gamma) for some positive γ, optimizing h yields (K_z(λ)−H=O(λ^{2γ/(γ+2)})) at η=0. This is a sufficient rate from a measured geometric regularity assumption, not an optimal exponent for every morphology.
* The statement is valid with conservative labelled-solid sets because smaller S⁻ only weaken the conclusion. False solid labels matter: certifying them requires segmentation/registration uncertainty handling not supplied by this theorem.
* The coefficient 2 arises from the two lateral coordinates and the explicit box average, not a calibrated material constant. Quantities are normalized to the cell dimensions; rescale coordinates consistently before applying to a real stack.

Run `python3 check.py | cmp - replay.txt` for the exact one-column normalization and finite-contrast budget arithmetic. There is no experimental readout, ion-selectivity claim, or operating limit inferred.
