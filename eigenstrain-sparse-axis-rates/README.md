# Orthogonal versus oblique diffraction axes: sharp conditional stability with only three views

Author-checked research draft; not independently reviewed or experimentally validated.

The [five-axis result](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8fe46cdafe426cb0123a91ec3dcbd56ccc58f114/eigenstrain-five-axes) gave the minimum for a uniform L² inverse under equilibrium. Here an a priori H^s bound compensates for missing views, but the best attainable rate depends on placement. This addresses the specific question of fewer rotations raised in [Lionheart and Withers after Theorem 7.1](https://iopscience.iop.org/article/10.1088/0266-5611/31/4/045005), and quantifies the risk of using a small number of axes in the type of axial readout used by [Uzun and Korsunsky](https://doi.org/10.1016/j.actamat.2025.121872). We measure errors *after* full independent scalar Radon inversion, not in raw detector intensities.

## Results

Stress is compactly supported in a fixed bounded region with nonempty interior, is in H^s(ℝ³) for fixed s>0 with a fixed norm budget (absorb it into constants), is symmetric and is divergence-free. Data are the resolved axial elastic strains in product L², with deterministic error at most ε. Elasticity is homogeneous isotropic with positive bulk and shear moduli. Claims concern reconstruction in L²:
- Three orthogonal axes have exactly minimax order ε^(s/(s+2)).
- The three normalized nonorthogonal directions (1,0,0), (1,1,0), (1,1,1) at Poisson ratio 1/4 attain order ε^(s/(s+1)). This is optimal among three fixed designs at this elasticity; none can have a better uniform exponent.
- The order ε^(s/(s+1)) also holds for this explicit oblique design in an open neighborhood of Poisson ratio 1/4, by openness of its projective nonsingularity. It is not claimed for every ν, all oblique designs or arbitrary elasticity. For example if Lamé λ=0, the axial constraints of three linearly independent axes are a linear congruence of the orthogonal problem, so this improvement need not hold at ν=0.

## Compact-support Fourier concentration estimate

For scalar or matrix f supported in a fixed spatial ball and any coordinate j, a measurable frequency set whose fibers parallel to ξ_j have length ≤δ holds at most C δ ||f||₂² of its Fourier energy. Indeed apply partial Fourier transform in the other two coordinates; Cauchy–Schwarz on the bounded x_j support bounds the uniform squared value along each fiber by the partial transform's x_j L² norm times the support length. Integrate in the other coordinates and use Plancherel. The same holds for a finite union of such sets, with constants summed.

In particular, a fixed smooth homogeneous characteristic cone (smooth curve of directions on the unit sphere) has this nonconcentration property for its Euclidean δ-neighborhood, with constant independent of δ small. Cover the compact curve by finitely many smaller charts in which it extends conically as a Lipschitz graph over the other two frequency coordinates, taking some nonzero gradient component as the graph coordinate. At a regular homogeneous zero Euler's identity implies the other coordinates are not both zero for such a choice. Away from a ball of radius Cδ, the cone's δ-neighborhood in each smaller chart lies in the δ-times-a-constant vertical neighborhood of the enlarged graph; each corresponding fiber has length O(δ). The origin ball also lies in a thin slab. For finitely many planes, one can use the simpler direct union of coordinate slabs after the appropriate rotations. This estimate prevents a fixed compact specimen from concentrating all bounded-frequency energy on an arbitrarily thin set of blind frequencies.

## Orthogonal design: two derivatives lost, and why

Normalize the three views to the axes. Isotropic diagonal compliance is invertible, so the measured data give the diagonal stresses. The remaining three off-diagonal stresses satisfy the equilibrium system with determinant −2 ξ₁ ξ₂ ξ₃ (up to sign), and norm of its adjugate ≤C|ξ|². The right-hand side has size ≤C|ξ| times the diagonal readout. Excluding |ξ_i|≤δ gives
```
|σ̂(ξ)| ≤ C (1+|ξ|²/δ²) |ŷ(ξ)| ,
```
because at least one |ξ_i|≥|ξ|/sqrt3. Take δ a fixed sufficiently small constant so the excluded union contains at most half the Fourier energy of any supported difference. For |ξ|≤N on the remaining set, the integrated stress bound is C N⁴ ε². The high-frequency tail is ≤C N^(-2s). Absorbing the excluded mass and optimizing N gives ε^(s/(s+2)).

To see it cannot improve, take a compact double-curl wave packet pointing in ξ=e₁, with constant potential P having only yz/zy entries. Its diagonal symbol is −2 ξ₂ξ₃ P_yz in the first diagonal and identically zero in the other two. The diagonal leading and first-order wave terms are exactly invisible. With normalization N^(-s-2) in front of the double curl acting on ψ cos(Nx₁), the stress separation has order N^(−s) within bounded H^s, but the three axial readouts (including the trace terms from Poisson response) are O(N^(−s−2)); no spurious first-order signal comes from the envelope because those diagonal entries contain transverse derivatives only. Opposite packets yield the deterministic lower bound by sharing a midpoint record at noise of that order.

## Oblique design: simple angular zeros and only one derivative lost

Let C E=E+(tr E)I/2 (overall positive scale immaterial), corresponding to ν=1/4. On the three-view invisible strain subspace use
```
E_A = [[0,1,0],[1,-2,0],[0,0,0]],
E_B = [[0,0,1],[0,0,0],[1,0,-2]],
E_C = [[0,0,0],[0,0,1],[0,1,-2]].
```
The three independent axial functionals directly give these exactly as a basis for their kernel. Equilibrium on this missing space is the 3×3 pencil with columns (E_A−I)ξ, (E_B−I)ξ, (E_C−I)ξ. Its homogeneous cubic determinant is
```
−x³ + 3x²y + x²z − xy² − 2xyz + xz² − y³ + 3y²z − 5yz² − z³.
```
The included rational symbolic checker obtains the determinant and verifies the gradient has no nonzero complex projective common zero, by covering the three affine charts and checking a unit Gröbner basis on each. In particular the real zero directions form a smooth characteristic cone. Compactness plus the implicit function theorem give |det| bounded below by a constant times angular distance to that cone on the unit sphere, including away from the zero set. Since the adjugate is uniformly bounded on the unit sphere, the missing-stress amplitudes for noncharacteristic ξ are bounded by data times C|ξ|/dist(ξ,cone); the right side of the normalized equilibrium system is bounded by the directly recovered strain. Near the origin one may include a fixed-radius bad set. Outside the δ-neighborhood and at |ξ|≤N the squared bound is C N²ε². Use the same fixed-support nonconcentration estimate and H^s tail, yielding the better order ε^(s/(s+1)). Projective nonsingularity is open: on the compact complex projective unit representatives the gradient stays uniformly separated from zero and varies continuously with elastic coefficients. The same smooth real-cone and recovery proof then applies to nearby ν.

For any three (indeed any four) fixed axes, the [determinant argument and compact double curl](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8fe46cdafe426cb0123a91ec3dcbd56ccc58f114/eigenstrain-five-axes) supply a null direction and a unit-size packet with O(1/N) error. Scale by N^(−s); any feasible-data uncertainty estimate must consequently be at least c ε^(s/(s+1)) in this asymptotic sense. This establishes the optimum for the proposed oblique configuration. No exact null stress on L² is implied by the packet, and the cone itself has measure zero.

## Verification and use

Run `python3 check.py | cmp - replay.txt` with SymPy (the certificate uses only exact rational Gröbner arithmetic). The order statements expose a design criterion: avoid multiple angular zeros rather than merely maximizing the finite-dimensional axial-fit Jacobian. Fixed spatial support, positive constitutive bounds and an explicit H^s prior matter. No claim is made about calibration, angular access, physical admissibility of a prescribed restricted eigenstrain basis, or a finite scan's experimental accuracy.
