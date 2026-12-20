# Three-dimensional curvature probes separate boundary energy and mobility

Research draft, author checked; no independent review or experiment.

In the [equal-junction planar model](https://github.com/SHIN09-git/microstructure-transport-limits/tree/913ca004f7d6b24b4ba15590d675b6024e2561e6/grain-triple-hidden-anisotropy), mobility can compensate a nonconstant scalar stiffness in every unforced curvature-speed measurement. For the standard 3D smooth [anisotropic mean curvature law](https://www.cambridge.org/core/journals/european-journal-of-applied-mathematics/article/diffuseinterface-approximation-and-weakstrong-uniqueness-of-anisotropic-mean-curvature-flow/C9742BB9E58955806C4B84DE2E9BA05C), the two tangential curvature modes make a qualitative difference. We give a full local-law uniqueness theorem and determine what sphere and cylinder tests can and cannot see. This is geometry of the model, not a practical ion-milled-grain recipe or an extrapolation from 2D images of a 3D specimen.

## Full curvature readout and scale gauge

Let γ(n)>0 be smooth with strictly positive stiffness A_γ=Hess_(S²) γ+γ I on the tangent plane at normal n, and let M(n)>0 be mobility. A twice-differentiable interface with second fundamental form L has normal speed −M(n) tr(A_γ(n)L) in the chosen curvature convention. Sign is immaterial for identifiability. Let B=M A_γ. At any n, three rank-one curvature matrices from curvatures in two orthogonal tangent directions and their diagonal determine the symmetric B by polarization, with nonzero curvatures known. A sphere and two suitable rank-one directions spanning the remaining unknowns are an equivalent implementation.

If two pairs produce the same speeds for all such local curvature probes, they have the same B. Thus A₂=c(n)A₁ where c=M₁/M₂>0. The tensor A_γ is Codazzi. Indeed the ambient capillarity map n↦γn+grad_(S²)γ has derivative X↦A_γ X, a tangent vector; commuting mixed derivatives and projecting tangentially gives the Codazzi identity. Using it for A₂ and A₁ yields
```
(X c) A₁(Y,Z) = (Y c) A₁(X,Z)
```
for all tangent vectors. If grad c were nonzero at a point, choose X with Xc≠0 and nonzero Y perpendicular to grad c and take Z=Y; positive stiffness gives a contradiction. Hence c is constant on the sphere. The homogeneous solutions of A_γ=0 are the restrictions of ambient linear forms (the capillarity map has zero derivative, equivalently trace gives (Δ+2)γ=0). Therefore:
```
γ₂ = c γ₁ + v·n,     M₂ = M₁/c.
```
The v term is the usual orientation gauge, absent for an even energy; the remaining constant scale is intrinsically absent from pure curvature data. Unlike a curve, the two-dimensional tangent space is essential to show c constant. For constructive recovery, write A=B/M and substitute it in Codazzi: for tangent i=1,j=2 and k=1,2, the identity
```
(∂_i log M) B_jk − (∂_j log M) B_ik = ∇_i B_jk−∇_j B_ik
```
is a two-by-two invertible system for grad log M (its determinant up to sign is det B). Integrate the exact recovered gradient up to a constant and invert (Δ+2) on the even subspace to recover γ from tr A. This constructive statement is for smooth exact consistent B. It does not assert a joint noise rate or that a poorly conditioned pointwise curvature design is adequate.

## Why any finite list of cylinder axes plus spheres can still miss anisotropy

Take an isotropic reference with B=K I. A sphere's initial shape has L=I/R; all copies of that test only read tr B. For any sufficiently small smooth even perturbation f to γ=1, choosing M=2K/tr A_γ makes the entire sphere normal velocity exactly equal to the reference, irrespective of its radius. Every fixed cylinder axis tests normals on just its orthogonal great circle. For any finite list of axes, the complement of the union of their great circles contains an open spherical patch and its antipode. Choose a nonzero small smooth even energy bump supported there. On all listed circles γ and stiffness agree exactly with their isotropic values; as M does too, every specified cylinder result is also identical. The bump can be made small enough to preserve strict positivity. These assertions concern local curvature-speed readouts on spheres and ideal cylinders; they do not use a particular specimen to realize every test.

## A one-parameter cylinder family plus spheres rules out all hidden even smooth energy at isotropy

Let one laboratory polar axis be fixed. Probe **all horizontal cylinder axes** (azimuthally varied axes perpendicular to that pole), along with a sphere. For each normal n away from the two poles the cylinder with that normal and horizontal axial direction has meridional curved direction e_θ and azimuthal flat direction e_φ. Suppose the sphere and all these cylinders match the isotropic reference speeds. After dividing by radii their data give tr B=2K and B_θθ=K; since M>0 this is A_θθ=A_φφ. In colatitude θ and longitude φ this is the linear identity
```
γ_θθ − cot θ γ_θ − csc² θ γ_φφ = 0.
```
For longitude Fourier index m and x=cos θ this becomes f_m''(x)+m² f_m(x)/(1−x²)²=0, because the first two colatitude terms cancel their first x derivative. With t=atanh x and f_m(x)=sech(t) u_m(t) one obtains the constant-coefficient equation u_m''+(m²−1)u_m=0.

For |m|≥2, a C² energy on the sphere has f_m=O(1−x²) near each pole: in tangent coordinates take the local Taylor series up through first order, whose constant and linear terms carry only modes 0,±1. Thus u_m tends to zero as t→±∞, incompatible with a nonzero oscillatory solution. For |m|=1 the solutions are u_m=C+Dt; C² pole regularity excludes D, as a t term divided by no more than the geometric sinθ would have unbounded directional derivative. The surviving ±1 modes are ambient linear x/y coordinates. For m=0 one obtains a constant plus a multiple of cosθ. So γ is constant plus an ambient linear form; for an even γ it is constant, and the sphere speed then implies constant M. No energy/opacity analogue of the planar sixfold ambiguity survives this particular full meridional cohort. One measured cylinder orientation, or any finite set of axes, does not suffice. This restricted result compares against isotropy, not pairwise uniqueness or stable inversion for arbitrary unknown anisotropic pairs from those two scalar fields.

Run `python3 check.py | cmp - replay.txt` for the exact mode transformation and a Codazzi-component determinant check using SymPy. Known curvature, cleanliness of the model and smoothness at the poles are hypotheses. Nothing here claims a fabricated specimen, a measured constitutive parameter, or a journal tier.
