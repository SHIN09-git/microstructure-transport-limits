# A radial clamp changes active multilayer diffusion exactly when its mechanical concentration coupling is nonconstant

Author self-check; no independent review, priority, or experimental claim. Primary context: [Li-ion multilayer stress under varied chemical and mechanical boundary conditions](https://doi.org/10.1088/1674-1056/ac11de) and [mechanical modeling of active core–shell particles](https://doi.org/10.1021/acs.jpcc.7b05096). The [homogeneous core](../chemoelastic-sphere-clamp-impedance/README.md) previously gave an exact terminal integrator shift without changing diffusion decay. The result here gives a criterion for its failure with an actively exchanging radial composite.

## Framework and reciprocal mechanical update

Take positive bounded radial mobility, isotropic elastic moduli and unstressed chemical slope, each bounded away from zero; bounded scalar radial eigenstrain coefficient β; spherical finite layers are allowed. Perfectly bonded mechanics, radial traction, no residual stress or inertia. Chemical potential and normal flux are transmitted across every internal interface; no outer chemical flux in the decay experiment. The concentration Hilbert space uses physical volume measure on the ball, all fields radial. Clamp displacement is the radial surface value u_R, and a physical spring k contributes surface area times k u_R²/2. Let A denote surface area. Solve auxiliary homogeneous elasticity with unit outward normal traction, no eigenstrain, displacement w, surface compliance c_*=w_R>0. Define the radial function f=3Kβ div(w)/A.

Let u_c minimize unconstrained mechanical elastic energy with eigenstrain βc I. The two elasticity weak equations and symmetry give u_c(R)=∫fc. For the clamped solution linearity gives u_{c,k}=u_c−k u_{c,k}(R)w and u_{c,k}(R)=u_c(R)/(1+k c_*). Substituting in energy (using unforced minimization to cancel the linear term in u_{c,k}−u_c) shows an additive minimized energy exactly

    (A/2) k/(1+k c_*) × (∫ f c)² .

The chemical Hessian therefore changes by τ f⊗f, τ=A k/(1+k c_*), where the tensor notation uses the physical volume inner product. With layered constant K,G, the auxiliary displacement has form a_i r+b_i/r² within each layer, so f is constant on each piece if β is. This update does not assume discrete diffusion or approximate chemical homogenization.

## Sharp spectral criterion

Restrict to fixed total mass perturbations; P is the orthogonal mean-zero projection. Let H be the compressed free chemical Hessian on that space. Minimizing elastic energy defines a bounded positive-semidefinite quadratic form; the uniformly positive chemical part makes H bounded, self-adjoint and coercive. The spring changes H to H+τ v⊗v with v=P f. Let M be the positive self-adjoint radial Neumann mobility operator on this space, with form ∫ mobility × |∇μ|² on the radial H¹ subspace. The compact Neumann inverse follows from the bounded-ball Rellich theorem and mean-zero Poincaré inequality. The positive diffusion decay rates are reciprocals of the eigenvalues of

    T_τ = M^(−1/2)(H+τ v⊗v)^(−1) M^(−1/2).

Indeed the decay eigenproblem is (H+τ v⊗v)c=λ M^−1 c after projection; setting z=M^(−1/2)c yields this compact eigenproblem, and the converse follows by applying the bounded inverse Hessian. It uses the energy operator domain, not an assumption that arbitrary trial concentrations satisfy interfacial potential matching.

For two distinct finite spring settings, τ strictly increases. If v=0 nothing changes on the mass-zero space. If v≠0, the resolvent identity (or rank-one inverse formula) gives a nonzero positive rank-one T_{τ₁}−T_{τ₂}; M^(−1/2) is injective. Every decay rate is nondecreasing and at least one is strictly larger. Indeed, if every eigenvalue were equal, each projection on the first n eigenvectors of T_{τ₂} attains the Ky Fan sum for that operator, and its trace against T_{τ₁} can be no larger than the same sum. It must therefore annihilate the positive difference. These eigenvectors form a complete basis because T_{τ₂} is injective, so the difference would vanish. Thus the criterion is exactly whether f is a.e. constant throughout the chemically communicating active ball. It would not be this criterion if each layer conserved its own mass or material/mobility changed upon clamping.

This is a spectrum statement, not a guarantee that a particular boundary apparatus excites or sees the shifted decay.

## Exact one-moving-mode example

Use homogeneous elastic K,G but variable eigenstrain coefficient β(r). Let C₀=12KG/(K+4G/3), and choose χ(r)=L−C₀β(r)²>0, with L fixed large enough. Radial force balance gives div u=3K βc/(K+4G/3)+b₀. The free surface traction gives b₀=4G mean(βc)/(K+4G/3), since u_R/R=mean(div u)/3. Therefore the free chemical Hessian before projection is Lc−C₀β mean(βc). The unit-traction displacement satisfies div w=1/K and w_R=R/(3K); with s=kR the clamped Hessian replaces −C₀ by −C₀+9K s/(3K+s) in this last mean term. Take smooth positive β=β₀+b φ, where φ is the first nonconstant radial Neumann mobility eigenfunction normalized to mean φ²=1 and mean φ=0 (for instance choose constant mobility). Then the radial mode φ has chemical eigenvalue L+[−C₀+9K s/(3K+s)]b²; its diffusion rate is this times its mobility eigenvalue. All other mean-zero eigenfunctions keep chemical eigenvalue L. This explicitly realizes one moving radial mode, even though mechanical moduli and geometry do not change. Run python3 check.py and compare with replay.txt for the rational coefficients (not an eigenfunction discretization).
