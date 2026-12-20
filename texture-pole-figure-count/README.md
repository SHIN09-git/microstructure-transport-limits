# Minimal crystal pole-figure counts for orientation-averaged elasticity

Research draft, author self-checked; no independent review or measured diffraction data. [Roe's pole-figure inversion](https://doi.org/10.1063/1.1714396) and [Zuo, Humbert and Esling's Voigt–Reuss–Hill texture calculation](https://doi.org/10.1107/S0021889892004874) establish the harmonic framework and the sufficiency of even coefficients up to order four. We state an exact target-span and generic-minimal count in the **discrete reciprocal-lattice direction** design, and a no-exact-blind-reflection theorem with near-blind counterconditioning for cubic crystals. We do not claim the fourth-order reduction itself, the hexagonal example, or elastic bounds from texture are new.

**Model.** One phase with known single-crystal stiffness SPD and known symmetry G (proper rotations), a completely arbitrary right-G-invariant orientation probability on SO(3), and exact calibrated **whole pole figures**, meaning the even spherical distributions of R h (and its antipode) for selected crystal normals h. Symmetry-equivalent members have the same group-averaged right vector. Lattice directions are normalized nonzero reciprocal vectors, possible access/extinction/intensity and volume corrections not modeled. The recovered tensors are the **Voigt average C^V=E[R·C]** and the **average compliance E[R·S]** (inverted to the Reuss tensor), or their Hill average. This does not recover the full ODF, grain connectivity, morphology or the exact homogenized tensor from one-point texture alone.

## Target-span criterion and generic count

Tensor symmetries give the order decomposition of elasticity Sym²(Sym² R³) into harmonic degrees 0 twice, 2 twice, 4 once (apply Sym² to degree 0 plus degree 2). For each degree l let V_l=H_l^G be the right-invariant harmonic space. The chosen pole figure at h determines E[D_l(R)] v_l(h), where v_l(h) is the G-projection of the spherical harmonic evaluation vector at h and D_l the corresponding real rotation representation. The vector v_l(h) is defined by evaluation duality in a fixed invariant inner product. Thus for each degree, **exact recovery for all textures** holds iff every crystal vector at that degree needed for the stiffness and compliance targets lies in the span of the measured v_l(h_i). Sufficiency is linearity. For necessity if a needed vector projects nontrivially to the orthogonal complement, choose a right-invariant vector b in that complement detecting it and a nonzero left vector a. The two smooth texture densities 1±ε⟨a,D_l(R)b⟩ relative to Haar are positive for small ε and differ only in that harmonic block; Schur orthogonality gives identical whole measured pole figures, but distinct requested targets. Degrees zero need no data.

Since reciprocal-lattice directions are dense, evaluation vectors for them span V_l. Generic choices with m_l=dim V_l give full rank (the determinants are real analytic and not identically zero); simultaneous ranks for l=2 and 4 are possible since the finite collection of open dense rank conditions intersects the dense lattice designs. For representative symmetries below, m₄≥m₂, hence m₄ always suffices. For **generic** known single-crystal stiffness, fewer than m₄ lattice normals cannot suffice even when chosen after seeing its constants: there are only countably many shorter lattice lists, and each accessible span in V₄ is a proper linear subspace. The degree-four component of G-symmetric SPD stiffness can vary on an open subset of V₄ (add a small fully symmetric harmonic tensor to an isotropic SPD background), so a countable union of proper spans misses almost every such component. The required count may be smaller for nongeneric tensors (zero anisotropy, a lucky target span, or an alternate prior), or when arbitrary continuous nonlattice directions are allowed. This is exact identification rather than approximate design at a finite noise target.

| Representative proper rotation group | m₂ | m₄ | Generic minimum whole figures |
|---|---:|---:|---:|
| Triclinic 1 | 5 | 9 | 9 |
| Monoclinic 2 | 3 | 5 | 5 |
| Orthorhombic 222 | 2 | 3 | 3 |
| Trigonal 32 | 1 | 2 | 2 |
| Tetragonal 422 | 1 | 2 | 2 |
| Hexagonal 622 | 1 | 1 | 1 |
| Cubic 432 | 0 | 1 | 1 |

For 2, only even azimuthal orders remain (rotation by π); for a dihedral group about the principal axis retain multiples of its rotation order, and one real member of each nonzero ±azimuthal pair after the perpendicular twofold projection (m=0 survives at these even l). The cubic degree-four space is the invariant harmonic of Σx_i⁴. These counts apply to the listed rotational groups, not all lower-symmetry variants of the same crystal systems.

## Cubic: no integer Miller normal is exactly blind, but some are badly conditioned

Let `I4` be the fully symmetric tensor with polynomial |x|⁴ and
   
     Q = ∑ e_i^(⊗4) − (3/5) I4,     K(h)=∑ h_i^4−3/5,    ||Q||_F²=6/5.

The projected fourth trace-free pole moment M_h then satisfies M_h=(5/6)K(h) E[R·Q]. Indeed the right symmetry projection of the trace-free fourth evaluation onto the one-dimensional invariant space is (K(h)/||Q||²)Q. Both cubic stiffness and cubic compliance have known isotropic parts and a known scalar multiple of Q, so any K(h)≠0 yields both requested textures. Error in the normalized pole moment is multiplied by exactly 6/(5|K(h)|) in this coordinate, before crystal anisotropy constants and any final Reuss inversion. The best geometric absolute sensitivity is at the {100} normal (K=2/5); a higher allowed harmonic reflection along that same direction has identical geometry, though actual diffraction intensity and extinction matter independently.

For cubic integer Miller indices m=(a,b,c)≠0, K(m/|m|)=0 would imply 5(a⁴+b⁴+c⁴)=3(a²+b²+c²)². Let j be the number of odd indices. Modulo 8 the left equals 5j. For j odd the right equals 3; neither j=1 nor j=3 works. For j=2 the square sum is 2 mod 4 so right equals 4, not 2. Thus j=0 and all indices even; cubically scaling out 2 gives infinite descent. There is no exactly blind nonzero cubic lattice reflection. But near blindness is real: for adjacent Fibonacci numbers a,b with c=0, the numerator reduces to 2(a⁴−3a²b²+b⁴), which factors as 2(a²−ab−b²)(a²+ab−b²). The first factor in parentheses is ±1 by the Fibonacci recursion and the other has quadratic growth, so |K(h)| is of order max(a,b)^(-2). This sequence approaches the continuous blind direction with a/b tending to the golden ratio. Thus nonzero does not imply a usable error condition, and the geometric optimum is meaningful.

Run python3 check.py | cmp - replay.txt for exact cubic normalization, residue obstruction and Fibonacci check. It does not simulate detector intensities.