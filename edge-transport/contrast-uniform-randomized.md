# A contrast-uniform randomized relative conductivity bound

Research draft, continuum model. The randomized curvature-limited protocol
in dimensions 2 and 3 retains its query count uniformly in constituent
contrast, under a known positive reach floor on the two-phase interface.
For any strictly positive phase conductivities normalized to eta and 1
(0<eta≤1), a fixed unit load e, and failure probability delta, its
relative epsilon prediction takes at most

    C_{d,rho} epsilon^(-2(d-1)/(d+3)) (1+log(1/delta))

ideal binary phase-label queries. The constant is independent of eta.
This is a query bound; neither contrast-independent PDE computation nor
measurement feasibility is claimed. The earlier matching lower at any
fixed nontrivial contrast remains valid; this does not assert a lower
bound uniform as eta tends to 1.

The essential strengthening is a contrast-uniform estimate for *weighted*
phase gradients on separated C^{1,1} interfaces; unweighted low-phase
bounds are not needed. The proof below concerns two scalar isotropic
constant phases with no triple junction, not a general statement for
all anisotropic or multicomponent systems.

## Uniform weighted gradient estimate

Let Γ be an interface with reach≥rho_0 and uniformly controlled
C^{1,1} graph charts (fixed reach and a uniformly controlled smooth
reference in the application). Let U be the affine-plus-periodic cell
potential, k=e·K e its energy. Then, uniformly for eta>0,

    ess sup sigma |grad U|² ≤ C_{d,rho_0,charts} k.

For a point away from Γ by a fixed chart radius this is an interior
harmonic gradient bound on a ball in a single phase, applied to
sqrt(sigma) U so its gradient L² norm is bounded by k^1/2.

Near a point of Γ choose a graph p(y)=(y,phi(y)) on a tangential cube,
with slope bounded and Hessian norm bounded in the chart. We first
flatten in coordinates of bounded C^{1,1} character such that the
coordinate transverse direction is normal at the boundary. Write n
for the unit graph normal and n_{|s|} for convolution in a smaller
tangential chart at spatial scale |s|. The map

    F(y,s)=p(y)+s n_{|s|}(y),           F(y,0)=p(y)

has uniformly Lipschitz derivative. In fact n is Lipschitz, so
D_y n_s and ∂_s n_s are bounded by C Lip(n), while D_y² n_s,
∂_s D_y n_s and ∂_s² n_s are bounded by C Lip(n)/|s| for s≠0.
These bounds follow by differentiation of the mollifier and
subtracting a constant normal from kernels of mean zero for the
terms with scale derivatives. Multiplying by s in F gives bounded
second derivatives off the interface; the first derivatives have
matching boundary limits Dp and n. Thus this is C^{1,1}
across the interface. Taking a fixed smaller chart makes its
Jacobian uniformly invertible and the map bi-Lipschitz (compare
DF with its invertible value at the chart center). Its sign
half-spaces map to the corresponding phases. In these coordinates
the phase conductivity is sigma_± times a common uniformly
elliptic Lipschitz matrix A(y,s), and A(y,0) has no
tangential-normal mixed entries. Using just ordinary vertical
graph flattening would not give that last property.

Reflect the negative half into the positive half, and define
v_+ = sqrt(sigma_+) U∘F on the upper half;
v_- = sqrt(sigma_-) U∘F(y,-s) on the upper half.
The reflected coefficient matrices A_+,A_- have the same trace
at s=0, since the spatial reflection J flips only the last coordinate
and the tangential-normal mixes vanish there. In the two component
space perform the constant orthogonal rotation into coordinates

    w_D = (sqrt(sigma_-) v_+ - sqrt(sigma_+) v_-)
                                   / sqrt(sigma_++sigma_-),
    w_N = (sqrt(sigma_+) v_+ + sqrt(sigma_-) v_-)
                                   / sqrt(sigma_++sigma_-).

Continuity of U gives the zero boundary trace of w_D. The transmission
identity gives zero conormal of w_N: its conormal is the sum of the
two original normal currents with the geometric sign reversal on the
reflected side. The upper-half coupled divergence system has coefficient
B=O diag(A_+,A_-) O^T in component indices, where O is the displayed
rotation. Ellipticity and Lipschitz norms of B are uniform because O is
orthogonal. Its boundary trace is I on component space tensor A(y,0).

Now reflect w_D oddly and w_N evenly into the full chart. Extend B by
conjugation with the component parity matrix diag(-1,+1) tensor the
spatial reflection J. This extension is continuous across the boundary
and Lipschitz, since its upper trace commutes with the conjugation.
The extended solution is weakly harmonic for this full, uniformly
strongly elliptic Lipschitz-coefficient system. To see it in the weak
form, reflecting the lower integral replaces the test by its odd
component pairing for w_D (zero trace), and by its even pairing for
w_N (zero conormal). No additional boundary source is present.
Weighted energy is preserved up to chart metric constants by the
isometric component rotation and even/odd copies. Apply the classical
interior gradient estimate for strongly elliptic divergence-form
systems with Hölder coefficients, subtracting one componentwise
constant to use the Poincaré bound by its local gradient L².
For primary context and the global periodic Hölder setting, see
[Li–Nirenberg 2003](https://doi.org/10.1002/cpa.10079), in particular
their discussion of the classical interior regularity estimates and
the Hölder case of Theorem 1.9. Here the reflected coefficients are
genuinely uniformly elliptic on all two-component gradients, even
when the original ratio diverges. Pullback to each phase bounds its
weighted gradient by C k^1/2. This proves the estimate and gives
bounded one-sided traces.

## Consequence for the narrow-collar shape correction

Apply the estimate to the explicitly smoothed reference of the
randomized probing theorem. Its reach and C^{1,1} graph constants
remain bounded uniformly as geometric error h tends to zero, and its
reference energy k_0 is positive. The normal displacements satisfy
||u||_infinity≤C h and the collar deformation derivative
||DV||_infinity≤C sqrt(h) on volume O(sqrt(h)), with constants from
geometry alone. Its pullback coefficient obeys

    A_T = A_0 + B + R,  A_0=sigma_0 I,
    |R|≤C sigma_0 |DV|²,   A_T≥c sigma_0 I.

Both inequalities are geometric, independent of eta. In completing the
square for the lower energy, use the weighted quadratic
c∫sigma_0 |q|², instead of a coercivity constant based on the minimum
phase weight. The energy remainder is then bounded by

    C∫ [ |R| |g_0|² + sigma_0^(-1)|(A_T-A_0)g_0|² ]
       ≤ C ∫ sigma_0 |g_0|² |DV|²
       ≤ C k_0 h^(3/2).

The linear shape weight is
W=(1-eta)|g_{0,t}|²+(eta^(-1)-1)j_{0,n}².
Estimate its first term using the high trace (tangential continuity);
estimate its second term using the low trace
eta^(-1) j_{0,n}² = eta |(g_0)_low,n|². Thus 0≤W≤C k_0
uniformly in eta, and a single signed random height label produces
a correction estimator bounded by C k_0 h. Its Monte Carlo accuracy
at n reads and failure probability delta is
C k_0 h sqrt(log(2/delta)/n). Also k/k_0 is near one independently of
eta by the already proved signed-band monotonicity or by the same
shape expansion, so a relative error based on k_0 is a relative error
based on k. Set n∼h^(-(d-1)/2) log(2/delta) and
h∼epsilon^(4/(d+3)) with sufficiently small geometric coefficient
as before. The constant in the ideal label count now has no factor
from eta. When eta=1 return the known homogeneous tensor without a
query. Existence or numerical cost of a very-high-contrast reference
solve to relative precision remains separate.
