# Matching area and perfect-access capacity does not fix static Robin capacity

Analytic note, author self-check. This strengthens the static matching construction in [the preceding screened-gap note](../pitt-matched-static-capacity-dynamic-gap/README.md); screening is now zero in **both** readouts. [Grebenkov and Maurette](https://doi.org/10.1103/mtgh-d591) propose an approximation for reactive capacitance using area and electrostatic capacitance. We show why those two inputs cannot yield an exact universal formula. We neither challenge their reported approximation errors nor claim priority, a large relative error, or experimental verification.

For every fixed local Biot number B in (0,∞), take three disjoint equal disks of radius ε. Compare centers at the corners of a unit equilateral triangle (layout A) with centers at 0,d,2d on a line (layout C), tuning d so perfect-access capacitance agrees exactly. Then the two layouts have identical active area, identical perfect-access capacitance and the same local rate, but for small ε their static Robin capacitances differ. Here the dimensional Robin rate is held fixed across the layouts at each ε, while the family varies it in proportion to 1/ε. No claim is made for the fixed-rate limit over this family.

## One scale beyond the interaction mean

Put K(z)=1/(2π|z|). Write R_B for the resistance (reciprocal capacitance) obtained by minimizing Coulomb energy of a nonnegative mass-one flux on the three disks plus (ε/B) times its squared density integral. At B=∞ omit that penalty and admit finite-energy measures. Let L_B be the analogous minimum on the unit disk with coefficient 1/B, and choose a centered rotationally invariant minimizing probability g_B. Existence follows from compactness and lower semicontinuity of the Coulomb energy and, for finite B, the density penalty; rotation averaging does not raise the positive-definite quadratic energy. L_B>L_∞ since any probability density on the disk has squared integral at least 1/π. Perfect-access energy computed by allowing measures agrees with the infimum over densities: shrink a finite-energy measure radially by a factor tending to one and convolve with a nonnegative radial smooth approximate identity supported in the gap. The smooth densities stay in the disk, and their energies converge by the Fourier representation of the Coulomb energy and scaling.

Let M_ij=K(z_j−z_i) for distinct centers and M_ii=0; let Π project orthogonally off the vector 1. Uniformly for all fixed-layout centers in a bounded family with pair separations bounded below,
   
    R_B = L_B/(3ε) + (1^T M 1)/9 − ε ||Π M 1||²/(9L_B) + O_B(ε²).

Indeed, for an admissible flux, pull the flux from each disk back to a mass-p_i measure f_i on its unit disk, and put δ_i=f_i−p_i g_B. Write ‖·‖_B² for Coulomb energy plus the corresponding density penalty. The first variation towards the nonnegative competitor f_i/p_i proves ‖f_i‖_B²≥p_i² L_B+‖δ_i‖_B² (with δ_i=0 if p_i=0). The intradisk prefactor is 1/ε. In each cross interaction, Taylor expand K(z_j−z_i+ε(v−u)) on the two unit disks. The O(ε²) pointwise remainder contributes at most O(ε²) because the full measures f_i are nonnegative and their masses sum to one. The linear terms see only first moments of δ_i since g_B is centered. Each first moment is bounded by C‖δ_i‖_B: extend the coordinate on the disk to a smooth compactly supported test function and use Fourier Cauchy–Schwarz with the Coulomb multiplier 1/|ξ|. The smooth extension has finite squared Fourier norm weighted by |ξ|. Thus the linear terms cost at most Cε∑‖δ_i‖_B, absorbed in the intradisk penalty with correction O(ε³). The reverse estimate follows by taking f_i=p_i g_B, whose linear terms vanish. This reduces the infimum, with residual O(ε²), to minimizing (L_B/ε)∑p_i²+p^T M p on the probability simplex.

For p=1/3+v with 1^T v=0, this quadratic has unique interior minimizer for small ε: v=−(L_B/ε I+ΠMΠ)^{-1}Π M1/3 on the zero-sum subspace, with v=O_B(ε). Expanding the inverse yields the stated coefficient. B is fixed throughout, including the separate case B=∞.

## Matching cancellation, then strict separation

The exact pure-access match is valid for every sufficiently small ε: with d near 5/6, both energies are continuous in d (intradisk terms fixed and cross kernels uniformly continuous), and their leading interaction-mean difference has a strict sign change at d=5/6. Choose any intermediate root d_ε there. Uniform expansion forces d_ε=5/6+O(ε) since the untuned mean derivative there is nonzero.

The equilateral off-diagonal entries are equal so its centered row-sum norm is zero. At collinear separation d=5/6 the row sums in units of 1/(2π) are (9/5,12/5,9/5); hence the squared centered norm in actual units is 3/(50π²). Subtract the exact equality R_∞(C)=R_∞(A) from the difference at B<∞. The common interaction mean disappears:
   
    R_B(C)−R_B(A) = ε/(150π²) (1/L_∞ − 1/L_B) + O_B(ε²) > 0.

This is an exact non-determination for the prescribed same area and same static perfect-access capacity. For this family the resistance gap is order ε on top of order 1/ε, i.e. only a relative order ε². It is not a claim about large errors in the two-descriptor approximation.

Reproduce the exact row-sum constants and the sign envelope for the reaction penalty with `python3 check.py | cmp - replay.txt`.
