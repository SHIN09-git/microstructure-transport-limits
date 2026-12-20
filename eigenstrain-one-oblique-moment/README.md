# Four rotations need only one additional oblique moment beyond the four axial channels

Author-checked theory draft; not independently reviewed and not a detector experiment.

The [full transverse count](https://github.com/SHIN09-git/microstructure-transport-limits/tree/84295dd643a30259af46cf50e0afa054387d060c/eigenstrain-full-transverse-axes) established that four rotations suffice and are necessary at known nonzero Poisson ratio, if all transverse tensor moments are read. The [axial-only count](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8fe46cdafe426cb0123a91ec3dcbd56ccc58f114/eigenstrain-five-axes) is five. We bridge them with a detector design: four ordinary axial scalar channels plus **one additional scalar moment for only the first rotation**, attaining uniform equilibrium reconstruction. This uses the richer transverse data suggested after Theorem 7.1 of [Lionheart and Withers](https://iopscience.iop.org/article/10.1088/0266-5611/31/4/045005). It does not demand recovering a full diffraction pattern as an inverse object.

## Design

Use homogeneous known isotropic compliance with −1<ν<1/2, ν≠0, and the full line coverage, compactly supported or traction-free equilibrated stress, and Fourier-slice L² data norms of the previous results. Use normalized rotations
```
v₁=(1,0,0),  v₂=(1,1,0),  v₃=(1,1,1),  v₄=(1,2,3).
```
For rotations 2, 3, and 4 read only v_jᵀ ε v_j on each admissible ray, as in an axial scan. For rotation 1 read that axial moment and one extra scalar quadratic in direction cos φ v₁+sin φ r(θ), where r(θ) is the unit transverse direction perpendicular to both v₁ and the ray θ, with either consistent sign convention. The **same** nonzero offset angle φ is used for all first-rotation rays. For each known ν at least one of φ=jπ/8, j=1,…,7, works. Select it by the finite blind-axis calculation below. The stable bound may depend on the selected φ and ν; no uniform error conditioning is asserted for ν→0, where fewer than five rotations cannot work even with full transverse moments.

## One full tensor on the first rotation is already enough

Before selecting the one extra component, suppose the first rotation supplies full transverse tensor, while the other three supply only axial fields. At nonaligned Fourier direction n use the reduced formulas from the full transverse result. Write ε=σ−α(trσ)I, α=ν/(1+ν). The first full tensor determines trσ from ε_nn. Any other axial view yields the directional quadratic along its planar projected vector by adding α trσ and dividing by its squared projection length when that length is nonzero. The four chosen axes satisfy the four-view geometric criterion already proved; thus the four equivalent projected quadratics and the trace recover σ off alignment. At a direction aligned with rotations 2, 3 or 4 the first view is still a full nonaligned transverse view, and the remaining two nonaligned axes are pairwise nonparallel with it in projection, so a good pair remains. At n=v₁ it suffices to use the other three scalar views. On the yz block set T=trσ. If all three scalar values vanish, the second axis gives σyy=2αT and the third gives σyz=(3α−1)T/2. The fourth then gives (3−6α)T/14=0; α<1/3 implies T=0, so all the stress entries vanish. Continuity of these remaining scalar channels gives a stable neighborhood of n=v₁ without asking for any limiting first-rotation transverse basis.

## Replacing the full tensor by a single extra moment

Four pure axial measurements have a two-dimensional elastic strain kernel, with basis
```
A=[[0,-3,1],[-3,6,0],[1,0,-2]],
B=[[0,-3,0],[-3,6,2],[0,2,-4]].
```
The stress pencil has basis A+4tI and B+2tI with t=ν/(1−2ν). The determinants of these two basis matrices are
```
4(16t³+16t²−22t+3),    2(4t³+4t²−37t+18).
```
They have no common zero (exact polynomial gcd in the checker), so the binary determinant cubic of the pencil is nonzero for every physical t. At a direction where all four axial channels vanish for some nonzero equilibrium stress, that stress must be one of at most three singular projective pencil matrices.

None of these matrices can have rank one. A rank-one stress is proportional to zzᵀ and four equal zero axial strains would require (v_j·z)²=α|z|² for all j. If α≤0 there is no such nonzero z, since the axes span ℝ³. If α>0, normalize z₁=1 (nonzero by the first axis). The next two equations give 1+z₂=±sqrt2 and 1+z₂+z₃=±sqrt3; the fourth requires −1∓sqrt2±3sqrt3=±sqrt14, which is impossible. For instance sqrt14 is not in ℚ(sqrt2,sqrt3): the three quadratic subfields of this biquadratic field are exactly ℚ(sqrt2), ℚ(sqrt3), and ℚ(sqrt6), obtained by the three independent nontrivial sign-flip fixed fields. Equivalently, the calculator in the checker excludes all signed radical candidates by exact arithmetic. Thus each singular matrix has a one-dimensional kernel, giving at most three (unoriented) blind Fourier directions. At a given blind direction the invisible fiber is one-dimensional: if two distinct pencil matrices annihilated that same n, their entire span would be singular, contrary to the determinant check. No blind direction is v₁, by the previous three-axis calculation.

At a blind direction n, let p be the normalized projection of v₁ onto n⊥ and ζ=(v₁·p)². Since all four axial values vanish there, ζ σ_pp=α trσ. Because a full first tensor would resolve this stress, σ_pp cannot be zero. Now the additional moment on the rotated transverse direction v' has value
```
[(v'·p)²−ζ] σ_pp.
```
For a fixed n the excluded offset angles solving (v'·p)²=ζ are at most one nonzero angle modulo π for each choice of r sign: write the left side as the square of cos(β±φ) for the local angle β. Thus across at most three n and both signs there are at most six excluded angles in (0,π). At least one of the seven listed candidates avoids every exclusion. It resolves every small singular fiber that remained in the axial four-channel system. Away from the first-axis alignment the five-channel map now has uniform positive conditioning by compactness; if a ray-sign convention switches, both symbol limits were checked and each has a positive singular floor. Near the alignment the calibrated remaining scalars alone suffice. Plancherel completes the construction.

This four-rotation architecture is minimal in the number of rotations because even full transverse data on three fail. Within four rotations, four axial moments alone fail, so one extra scalar of the type specified is sufficient and is the minimum augmentation of four axial channels. No statement claims that other sorts of priors or alternative probes use the same budget.

Run `python3 check.py | cmp - replay.txt` with SymPy for the rational pencil and radical exclusions. The finite angle selection rule does not claim fitted accuracy for a particular machine. An independently measurable oblique quadratic per ray, full angular coverage, and known isotropic modulus/frame are assumptions.
