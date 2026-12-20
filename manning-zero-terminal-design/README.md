# A positive Manning ambiguity even for a zero-ended three-species diffusion couple

Author self-check, not independent review or an experimental inference. Extends the [incremental construction](../manning-single-couple-positive-fold/README.md) and [positive-root classification](../manning-branch-classification/README.md). The starting literature is [Sadhu et al., Acta Materialia (2024) 120000](https://doi.org/10.1016/j.actamat.2024.120000), [open manuscript Eqs. (6)–(9), §3.1](https://arxiv.org/pdf/2401.10684). The ternary zero-ended design removes subtractive cancellation in the intrinsic flux integral; it does not alone guarantee that the measured forces are in the uniqueness sector. This note gives an exact model counterexample matching that specific terminal pattern, not a counter-analysis of their measured Ni–Co–Fe rows.

## Theorem
There exist a constant-volume, strictly stable local ternary solid-solution thermodynamics, two smooth positive tracer laws on the interior of the composition path (equal near both terminal states), and a single step from a pure species 3 to a mixture of species 1 and 2 such that:

1. The two Manning-closed systems have an identical classical diffusion profile for positive annealing time, identical complete intrinsic and volume-frame flux fields, and identical lattice-marker histories.
2. There is a unique contact Kirkendall plane in similarity coordinates and it is stable, but the tracer vectors at that exact plane differ strictly.
3. Every component is absent at exactly one end. At the measured plane, components 1,2 have positive q and 3 negative (q is the negative intrinsic flux), precisely the directions from the zero-terminal integral. Nonideal cross forces permit g₂<0 despite q₂>0; it is this distinction, not an error in the flux integral, which is used.

All thermodynamic stability here is strictly convex molar energy on a neighborhood of the interior path in the simplex. Near the endpoints thermodynamic curvatures and the tracer laws are ideal/common. No atomic alloy, known CALPHAD assessment, global phase stability far from the path, or full matching experimental constraints are asserted.

## 1. Reference fold on the pure-to-binary line

Use λ=40/143 and κ=λ/(1+λ). In the companion notation put

    g₀=(1,−1/100,−1),  q₀=(1,20096/130977,−6137/130977),
    Q₀=Σq₀ᵢ=488/441,  z₀=1/20,
    r=q₀₁/(q₀₁+q₀₂),  T=(q₀₁+q₀₂)/Q₀>1,
    s₀=1/(1+r g₀₁+(1−r)g₀₂),
    c(s)=(rs,(1−r)s,1−s),   e=c'(s)=(r,1−r,−1).

Here 0<s₀<1, c(s₀)·g₀=0 and q₀=Q₀[(T−s₀)e+c(s₀)]. The scalar residual R(z)=zΣ q_i/(g_i+z)−κΣq_i satisfies R(z₀)=R'(z₀)=0 at the tuple; its three denominators are nonzero and all q_i/(g_i+z₀)>0. The 3×3 Jacobian of (R(z₀),R'(z₀),c(s₀)·g) with respect to the three g_i is invertible, determinant −1409002277600000/273386237201847, checked exactly. After multiplying all q_i by the same positive factor, that determinant is multiplied by its square and remains nonzero.

## 2. Build a diffusion profile whose unique marker visits s₀

Prescribe a smooth strictly positive probability density p(y), with mean zero, mass s₀ below y=1, and moment ∫₁^∞ yp(y)dy=T−s₀. Such a density can be constructed from a sufficiently small positive standard heat-Gaussian component of variance 2 and two normalized smooth symmetric compact bumps, one on each side of 1. At zero Gaussian weight the left parameters are mass s₀ and mean −(T−s₀)/s₀<1, and the right ones are mass 1−s₀ and mean (T−s₀)/(1−s₀)>1. For a small Gaussian weight, correct both masses and both moments by subtraction of its corresponding contributions, so these strict inequalities persist. Choose bump radii smaller than their means' distances to 1. Write S(y)=∫ᵧ^∞ v p(v)dv; mean zero and positivity imply S(y)>0 for all finite y (for y<0 equivalently use −∫₋∞^y vp(v)dv), and S(y)>y(1−s(y)) where s(y)=∫₋∞^y p. The function

    D(s(y)) = S(y)/(2p(y))

is smooth, positive, and equals 1 in both terminal neighborhoods by Gaussian tails. With y=x/√t, s(y) is precisely a solution of s_t=(D(s)s_x)_x since (D(s(y)) p(y))'=−yp(y)/2. It joins s=0 to s=1 and reaches s₀ at y=1.

Choose a smooth nonnegative compactly supported normalized velocity V(y) with V(1)=1/2, V′(1)<1/2, V(y)>y/2 for y<1, V(y)<y/2 for y>1, and V(y)<S(y)/(2(1−s(y))) everywhere. For instance, on a compact open neighborhood of [0,1] use the affine function y/2+δ(1−y), with small fixed δ>0. The upper gap is positive on that compact interval and the affine function is positive there after choosing a small enough negative-side extension; close the left cutoff entirely where y<0 and the right entirely where y>1, by multiplying with a cutoff in [0,1]. At both cutoffs the strict sign and upper bound persist; outside the cutoff use zero. Define Q(s(y))=V(y)/p(y), and set q(s)=D(s)e+c(s)Q(s). Then q1,q2>0 and q3<0 everywhere in the open composition range by the upper bound on V. At s₀, D/Q=T−s₀, so q(s₀) is exactly a common positive multiple of q₀. The physical marker equation in similarity/log-time is y′=V(y)−y/2, giving exactly one static plane y=1 with exponential linear stability in log-time. It is the contact-start marker (its trajectory x=√t starts at the origin; exterior trajectories have nonzero contact-time offset, using V=0 sufficiently far out).

## 3. Split the fold in a protected compact composition window

Pick a nonnegative smooth bump h(s) supported compactly near s₀ with h(s₀)>0 sufficiently small. Use the implicit-function equations

    [R(z₀+h)+R(z₀−h)]/2 = 0,
    [R(z₀+h)−R(z₀−h)]/(2h) = 0,
    c(s)·g = 0,

where R uses the prescribed q(s) and the unknown g. At h=0 the divided difference is R'(z₀), analytically extended since denominators are away from zero. At (s₀,0) the exact Jacobian above applies after scaling. Thus there is a common smooth g(s,h) near this point; choose h small in support and height and evaluate it there. The two weights a_i^±=q_i(s)/(g_i(s)+z₀±h(s)) are strictly positive and produce the same q(s) in the same g(s) by the scalar identity. They differ when h>0 and coincide with all smooth jets wherever the support is left. In outer collars with h=0 the formula supplies one shared law.

## 4. Join the same laws outside the window

For any given x=s in the open interval, define u_i=a_i/A>0, Σ u_i=1. The inverse Manning force for an appointed q is

    g_i = q_i/a_i − κ Q/A.

Therefore c·g=0 if and only if Σ c_i q_i/u_i=κQ. Let b=u₁/(u₁+u₂) and t=u₃. For any b∈(0,1) this condition has exactly one t∈(0,1):

    [c₁q₁/b + c₂q₂/(1−b)]/(1−t) + c₃ q₃/t = κQ.

The left side increases strictly from −∞ to +∞, and the solution is smooth in all arguments. In the collar where the two laws already coincide, keep the same b(s) and scale A(s) initially. Smoothly interpolate them, using a cutoff supported where the common collar data are available, to b=r and A=D(s) outside a compact interior subinterval. Solve the displayed equation for t in this interpolation to obtain the common a(s) and g(s). It agrees exactly on the overlap with the local law by uniqueness of t. In the terminal neighborhoods Q=0, b=r and A=D=1; there u=c solves the compatibility condition because Σq_i=0, hence a_i=c_i and g_i=e_i/c_i. The blended Gibbs–Duhem force g is common, smooth and has e·g=q·g/D>0, since q=M(a)g and M(a) is positive. The tracer coefficients D_i*=a_i/c_i are smooth and positive and equal to 1 near the terminals; exact zeros are terminal fractions, not vanishing tracer laws.

## 5. Realize the common force by one locally strictly convex Gibbs energy

Use plane coordinates c=c(s)+β n, with n a fixed unit tangent orthogonal to e; β=0 is the path. Ideal free energy is F_id=Σc_i log c_i. Let g_id(s)=e_i/c_i(s). Define smooth correction functions f(s), b₀(s) by f''=e·(g−g_id) and b₀'=n·(g−g_id). These specified derivatives are compactly supported away from the endpoints. Set

    F(c)=F_id(c)+f(s)+β b₀(s)+C β²/2.

At β=0 this produces F_ss=e·g>0 and F_sβ=n·g, and hence the projected chemical-potential derivative along the path is exactly g(s) because tangent components agree and both satisfy c·g=0. Choose C large enough that the Hessian determinant is positive along a compact segment containing the corrections, then restrict the transverse width by continuity. Away from the corrections f,b₀ contribute only affine terms, so the ideal Hessian plus a nonnegative transverse quadratic is strictly positive with no width limitation other than positive fractions. The tracer laws can be extended positively off the path in the same narrow region, by extending the functions D_i*(s) constantly in β there; they remain 1 near the endpoints.

The actual intrinsic flux is −q(s)s_x with both laws; its sum gives the same lattice velocity Q(s)s_x. The volume-frame flux is −D(s)e s_x, so the exact profile already constructed solves both systems. At x=√t and hence s=s₀, h(s₀)>0 and the tracer triples differ. Thus the full profile, zero-terminal advantage, unique stable marker, exact thermodynamic model and exact intrinsic flux do not themselves identify the positive tracer vector. The existing sign condition or one independent tracer calibration can still rule out the ambiguity. No manufacturing or measurement-performance claim is made.

## Reproduce
python3 check.py verifies the local fold, signed design, prescribed probability-moment inequalities, exact compatibility determinant and positive curvature. The pointwise gluing and actual similarity solution are established analytically, not inferred from that finite check.
