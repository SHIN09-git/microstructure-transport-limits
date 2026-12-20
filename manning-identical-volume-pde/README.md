# Identical volume-frame PDEs and identical contact markers with distinct ternary tracer laws

Author self-check; not peer review or a claim about any measured material. Starts from the explicit common-tensor point in [the exceptional second-read case](../manning-volume-frame-rescue-obstruction/README.md), related to [Sadhu et al. (2024), 120000](https://doi.org/10.1016/j.actamat.2024.120000). 

## Theorem
There are two smooth strictly positive ternary Manning tracer laws near one strictly positive composition, with the same explicitly strictly convex Gibbs model, that give **identical volume-frame diffusion PDEs** there under all volume-frame loading. A single incremental diffusion couple inside this neighborhood has both identical complete composition profiles and an exactly identical unique stable contact-start marker trajectory; the full intrinsic marker-plane flux vector also agrees. The second tracer coefficient at the marker nonetheless differs by exactly ninefold. Additional experiments seeing only volume-frame composition/flux in the same neighborhood cannot resolve the two laws. Other initially off-interface marker trajectories, other intrinsic marker data, or tracer readouts may resolve them. No claim is made for global domains outside the constructed neighborhood or for the authors' actual data.

## 1. A smooth common volume matrix
Take exact q,g,z_a,z_b and the algebraic reference composition c₀=c(u*) from the exceptional case, with .920<u*<.921. Put w_i^(j)=q_i/(g_i+z_j), j=a,b. Both give the same reduced volume mobility K₀=P_c M(w)P_cᵀ at c₀ with P_c=I−c1ᵀ. Its kernel is span{1}, and other eigenvalues are positive. The volume mobility map from the three positive tracer weights to symmetric 2×2 reduced entries has an invertible Jacobian at **both** branches. To verify this, represent the three entries by the bilinears on the columns of

    V(c) = [[c₃,0],[0,c₃],[-c₁,-c₂]],

a basis for c⊥ when c₃>0. The derivative of M(w)=diag(w)+λwwᵀ/A at w in the kth weight is

    e_k e_kᵀ + λ[(e_k wᵀ+w e_kᵀ)/A−wwᵀ/A²].

Since P_cᵀ identifies the two-dimensional chemical-force quotient with c⊥, nonzero determinant of these three derivative bilinears is equivalent to invertibility for any fixed reduced coordinates of K. The exact rational checker computes the determinant as a polynomial in u, reduces it modulo the quadratic defining u*, and shows that the two affine remainders have opposite, strictly nonzero signs throughout (.920,.921). The implicit function theorem applied separately to K(c,w)=K₀ then gives two smooth positive local weight branches w^a(c),w^b(c), each assigning the **same constant** K₀. Use D_i^*(c)=w_i(c)/c_i. This equality is not just on the first path.

## 2. One common strictly convex Gibbs model and experiment
Let d=P_{c₀} q, a nonzero vector in 1⊥; d·g=q·g>0 since c₀·g=0 and q=M(w^a)g. Let H=ggᵀ/(g·d)+Π_{d⊥}, with the orthogonal projector in the ambient three coordinates; H is positive definite and H d=g. Use a common quadratic molar Gibbs energy with Hessian H. For the affine path c=c₀+d u, its chemical force per unit u_x is g(c)=P_cᵀ H d, and at c₀ it is exactly g. Since K₀ H d=K₀g=P_{c₀}q=d (any force rep differing by 1 gives the same volume flux), the full path's volume-frame flux is −d u_x under both laws. Thus a scalar unit heat step u(y)=u_-+J G(y), y=x/√t, where G is the unit Gaussian step, gives the same entire exact concentration profile under both laws. Choose J>0 small enough that both terminal compositions and the entire path stay inside the neighborhood.

The laboratory-frame relationship makes the marker velocity equal to V_j(y)/√t with

    V_j(y)=J G'(y) 1ᵀ M(w^j(c(y))) P_{c(y)}ᵀ H d.

At c=c₀ both sums are Q=Σq_i. Choose y* to solve y*=2JQG'(y*) and choose u_- = −J G(y*), so both models have similarity fixed point y*, traversing c₀ at all positive times. On the small path both constitutive functions and derivatives are bounded. Thus each V_j'=O(J) uniformly in y, and for small enough J the similarity residual V_j−y/2 is strictly decreasing (bounded slope <−1/4), proving uniqueness and stability. In addition V_j has Gaussian tails from its G' factor; a backward exterior trajectory has nonzero contact-time offset (integrate in similarity time using the integrable O(G'(y)/y²) perturbation of −y/2). Hence the physical contact-start trajectory in both models is exactly x=y*√t. At c₀ the force and the intrinsic flux are equal, but w₂^b/w₂^a=9. The larger/smaller tracer ratio at the exact marker is also 9 since the concentration denominator is the same.

Consequently adding any number of measurements that only use the common volume-frame PDE and same known thermodynamics inside the neighborhood still cannot identify the tracer laws. This example uses **incremental** end compositions near c₀, not the pure-to-binary terminals of the independent zero-ended example; do not combine the two geometries. A second measurement of intrinsic response can fix the branch. Equal volume operators also mean this example does not have the alternate **volume-frame** response difference of the earlier family.

## Reproduce
Run python3 check.py. Standard-library Fraction verifies the determinant polynomials modulo the exact common-tensor quadratic. No eigenvalue approximation or solver is used in the determinant or existence proof.
