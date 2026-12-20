# A weighted corner graph gives the leading resistance of polygonal Brinkman media

Author-checked fixed-geometry theorem, not independent peer review, a numerical material model or an experiment. It generalizes the [exact two-square checkerboard logarithm](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c4a76125a2bcd8dc1ac05a82dbadc5a95276dbfb/logarithmic-brinkman-checkerboard/README.md). The graph here is not an assumed network approximation: its conductances are the exact leading coefficients of a continuum high-drag dissipation limit.

## Geometry and fixed-flux problem

On the unit two-torus penalize velocity by α on a nonempty polygonal set E and use zero drag on its complement, with unit viscosity. The finitely many connected open components of E have Lipschitz polygonal boundaries, and distinct component closures can meet only at finitely many isolated vertices. Near every such vertex there are straight incident E sectors of positive angle, separated by positive-angle complementary sectors. Periodic translates are included in these assumptions. A component may wind. For velocity mean m write v=R∇u with R(u_x,u_y)=(u_y,−u_x), and u with affine period increment a·w where a=Rᵀm and w∈Z². The fixed-flux energy is

    R_α(m)=inf_u [∫ |D²u|²+α∫_E |∇u|²].

This is directional resistance at prescribed *entire mean*, not the reciprocal of a single directional mobility component in an anisotropic tensor. It is the quadratic form of the inverse mobility tensor. The statement also applies to in-plane forcing for the periodically extruded three-dimensional model by averaging in the extra coordinate.

First suppose a annihilates all periods of loops inside each open E component. Then u can consistently be assigned a constant on each lifted component, with integer affine changes between its translated copies. Store one constant c_i per torus component. For a vertex p, store one value b_p. Each E incidence (i,p) has its sector angle θ_ip and a lift offset w_ip∈Z², so that its value in the chosen lift of p is c_i+a·w_ip. Choices of representatives only change conventions for the free variables. Define the finite weighted graph energy

    Q(a)=min_(c_i,b_p) ∑_(incidences i,p) θ_ip (c_i+a·w_ip−b_p)².

Then the sharp asymptotic is

    (log α)/α R_α(m) → 2 Q(a).

If Q(a)=0, the resistance is instead bounded and tends to the strain minimum under the hard constraint ∇u=0 on E. If a detects an open-component winding, then R_α(m)/α tends to the positive scalar energy inf ∫_E|∇u|² over affine-periodic H¹ functions u. Thus the three resistance scales are O(1), α/log α and α, and the middle coefficient is read from a finite periodic corner graph. Eliminating b_p gives pair conductance θ_ip θ_jp/(∑_i θ_ip) within that star.

## The open-component winding case

H² affine-periodic functions are dense in affine-periodic H¹. First divide the energy by α, then test any fixed smooth approximation: nonnegativity and the density establish convergence to the stated first-gradient infimum. If a·w≠0 for an open-component loop, convolve its tangent current with a small smooth periodic kernel supported in that component. Its divergence is zero and its mean is w, so Cauchy–Schwarz applied to ∫_E J·∇u=a·w gives a strictly positive lower bound for the infimum. Conversely when each such increment vanishes, local affine lifts define a single-valued descended potential on each E component up to its chosen constant; the corner construction below gives α/log α or better.

## Upper corner construction

Choose disjoint fixed-radius vertex discs. On E outside them keep the chosen constants, with their periodic increments. At each vertex put the common b_p value for radius below δ=α^(-1/2) log α and interpolate to each incidence's constant by the same radial logarithmic cutoff used in the checkerboard: derivative proportional to 1/r from about 2δ to a fixed outer radius, smoothly tapered at the ends. In each complementary sector interpolate the angular target smoothly between its adjacent E values, with angular derivative zero near the interfaces, and use the same radial factor. This matches both components of the first derivative on the rays. Outside the fixed discs a fixed smooth extension of these constant edge collars and vertex traces suffices; periodic lifts fix the additive increments. Noncontact corners carry a single prescribed value and require no log transition. The Hessian energy is O(δ⁻²)+O(1)=o(α/log α). Each incidence gives E energy θ_ip(c_i+a·w_ip−b_p)²[1/log(R/δ)+O(log(R/δ)^(-2))]. As log(R/δ)∼(1/2)log α, minimizing the constants gives the upper coefficient 2Q. If Q=0 the transition has zero amplitude at every vertex, so one can set u constant there and retain an α-independent H² trial with ∇u=0 on E. Compactness of normalized near minimizers, weak H² and the energy monotonicity give the stated hard-constraint limit.

## Matching lower coefficient

The upper trial bounds near-minimizing ∫_E |∇u|² by C/log α and ∫|D²u|² by Cα/log α. Each E component admits a consistent lifted representative of u since a annihilates its periods. Take its mean c_i. At a fixed outer radius R the sector mean differs from c_i+a·w_ip by O((log α)^(-1/2)), by component Poincaré and arc trace. At δ₀=α^(-1/2), use Poincaré on the gradient in the full vertex disc B_(2δ₀). Its constant part is controlled by the positive E-sector fraction and its fluctuation by δ₀² times the Hessian energy. This bounds the full-disc gradient square by C/log α. The scaled Poincaré and circle trace for u then show that all the sector means at radius δ₀ differ by O((log α)^(-1/2)) from a common disc mean b_p.

For each sector, Cauchy–Schwarz in r gives

    ∫_sector |∇u|² ≥ θ_ip [c_i+a·w_ip−b_p+O((log α)^(-1/2))]² / log(R/δ₀).

Sum over disjoint vertex sectors. The weighted Euclidean norm of the vector of exact jumps is at least Q(a)^(1/2), regardless of the chosen means; the finite error vector is o(1). This gives liminf at least 2Q. No bound on the absolute means of different components is needed.

The graph vanishes exactly when the constants can be consistently propagated across all contact vertices on the periodic lift. Equivalently the affine period a vanishes on the winding labels of all graph cycles, in addition to its open-component periods. The checklist depends on the **locations, incidences and angles** of the corner contacts, not just on E's volume or component count. It covers the stated isolated polygonal contacts only; shared edges, nonpolygonal cusps, and jointly shrinking contact geometries can produce other laws.

Run `python3 check.py | cmp - replay.txt`. It checks exact weighted-star reductions and the checkerboard coefficient in rational multiples of π; it is not a numerical Brinkman solve.
