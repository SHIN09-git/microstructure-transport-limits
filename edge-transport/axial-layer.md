# Axial layering and high contrast do not commute at an edge

Research draft, not peer reviewed. This is a constructive
periodic three-dimensional continuum result. Equal
high volume in a rounded edge core does not define
an electrically equivalent core when the axial mixing
scale is changed. The fine layer scale is taken through
homogenization; this is not a claim about finite
fabrication resolution.

## 1. Geometry and conclusions

Use the regular cubic checkerboard of cell period two
and the [alternating tapered tubes](rounding.md) around
each unit edge, with R(t)=κ min(t,1−t), 0<t<1 and
κ=1/8. Keep the alternating quadrants for r>λ R(t).
Inside that radius the material is all high on a
prescribed set of axial positions and all low elsewhere.
Use the same pattern on every edge (from its positive
coordinate orientation). Put T=log(1/λ) and choose
η=λ=e^(−T). Write
$$
    \zeta(t)=\frac{\int_0^t R(u)^2\,du}{\int_0^1 R(u)^2\,du}
        =\begin{cases}4t^3,&t\le1/2,\\
                      1-4(1-t)^3,&t\ge1/2.
          \end{cases}
$$
For a fixed duty fraction 0<f<1, the layer pattern
with n repeats is high where the fractional part of
nζ(t) lies in [0,f), and otherwise low. Its fraction
of high **core volume** is exactly f for every n
and T, by the change of variable dζ. Let k_(n,T)(e)
be the continuum effective quadratic form. Then
$$
 \begin{split}
 \lim_{n\to\infty}\lim_{T\to\infty} T\,k_{n,T}(e)
         &=\frac{\pi f}{2}|e|^2,\\
 \lim_{T\to\infty}\lim_{n\to\infty} T\,k_{n,T}(e)
         &=\frac{\pi}{2}|e|^2 .
 \end{split}                                                     \tag{1}
$$
The two operations do not commute, though all these
materials have exactly the same phase volumes at
each fixed T and f.

There is also a pair with a growing ratio. Set
\(f=T^{-1/3}\). For the **coarse** material put the
high core on one centered axial interval of length
\(\ell=1-(1-f)^{1/3}=f/3+O(f^2)\).
It has exactly the same core high volume f, since
ζ at the two endpoints differs by \(1-(1-\ell)^3\).
For the **fine** material choose the repeated pattern
above with a sufficiently large finite n(T). Then
$$
    k_{\rm coarse}(e)\sim \frac{\pi f}{6T}|e|^2,\qquad
    k_{\rm fine}(e)\sim \frac{\pi}{2T}|e|^2.                      \tag{2}
$$
The ratio is asymptotic to 3/f in every nonzero
direction. The existence of n(T) follows from the
fixed-contrast homogenization below; no quantitative
mesh-size bound or fabrication specification is
asserted. Both conductivities tend to zero.

Every physical edge has some high axial band and
some low axial band. Thus the original opposite
high cubes connect through the high bands, and the
opposite low cubes through the low bands.
The high and low parity graphs both wind in all
three directions; each of their lifted components
connects all cubes of that parity. The original
cubes retain a connected outer remainder, and
every band joins its corresponding remainder.
Consequently both phases percolate in all directions
in both constructions; no physical loss of a spanning
phase explains the difference in (1) or (2). We do
not claim a homeomorphism between differently layered
cores. At each T and f, two competing patterns differ
only on core volume, and on at most 2f of it; hence
their joint phase word total variation for k offsets
and a uniform common origin is at most
\((\pi\kappa^2/2)\,k f\lambda^2\), while the phase
fractions are exactly equal.

## 2. Coarse bands: integrate the sliced admittances

In a bridge band the transverse coefficient
from the cubic Robin formula is
\(\alpha_B^\pm\sim\pi/(4T)\).
In a gap band it is \(\alpha_G^\pm=O(\eta T)\).
These statements use \(\sqrt\eta T\to0\).
The lower argument applies the transverse estimate
on each axial slice and transfers the outer arc
means to the lifted high graph values using the
full-length remnant trace estimate. The maximum
pointwise multiplier is O(1/T); it controls the
weighted transfer error via the disjoint high
remainder energy. For the checkerboard, if
the total axial bridge length is ℓ, the resulting
lower graph coefficient is
\(\ell\alpha_B^-+(1-\ell)\alpha_G^-\) times
\(G(e)=2|e|^2\), up to a relative 1+O(1/T)
factor. In both the fixed-pattern and shrinking-duty
regimes ηT=o(ℓ/T).

A sharp upper bound requires care at the
axial interfaces between bridge and gap.
Let F_B and F_G be the two scalar upper radial
profiles normalized to one at the outer tube wall.
Use pure bridge profile in the entire bridge band
and extend it a distance μ *into the gap side*,
blending there to F_G. Extending the gap profile
into the high bridge is not allowed in this upper
bound; it could carry order-one disk energy.
In the gap side the bridge trial's transverse
cost is at most its actual bridge cost by
monotonicity. Convex blending therefore incurs
at most O(μ/T+μηT) additional transverse cost
per layer interface.

In the annulus both scalar profiles have
\(|F_B-F_G|\le C\tau/T\), where τ=log(R/r).
This follows from their common value at zero
and their convex decreasing profiles, with
boundary derivatives of orders 1/T and ηT.
The volume factor \(R^2 e^{-2\tau}\) shows
that the weighted squared discrepancy costs
O(T⁻²) per length there. In the blended inner
disk the coefficient is η (it is the gap side),
and the corresponding discrepancy cost is
O(ηλ²). Thus the axial derivative of the
blending weight contributes at most
\(C(T^{-2}+\eta\lambda^2)/\mu\).
The ordinary taper derivative charges from
the pure profiles are lower order, as in the
cubic rounding theorem. All upper fields have
matching tube wall traces, and the same
face-compatible exterior construction costs O(η).

For every fixed n the number of axial interfaces
is finite. Take μ=T⁻¹/², eventually shorter than
each available gap adjacent to a bridge. The
sum of blend charges is o(1/T), proving
\(k_{n,T}(e)\sim\pi\ell_{f,n}G(e)/(4T)\)
with \(\ell_{f,n}\) the Lebesgue length of its
bridge bands. As n→∞, \(\ell_{f,n}\to f\):
change variables to ζ and use periodic
averaging against the integrable inverse
Jacobian. For the single coarse band with
f=T⁻¹/³, the same μ is o(ℓ), and the blend
costs O(T⁻³/²)+O(ηλ²T¹/²) are o(f/T).
Thus the same sharp coefficient gives the
coarse half of (2).

## 3. Fine bands: homogenize at the fixed contrast first

For this step hold T, η and f fixed. Inside an
inner tube, write b_n(t) for its two-valued
layered coefficient. It weak-* converges on
each compact t-interval away from the edge
endpoints to
$$
 b_\perp=f+(1-f)\eta,\qquad
 1/b_n\rightharpoonup 1/b_\parallel
                      =f+(1-f)/\eta .
$$
The first displayed convergence means
\(b_n\rightharpoonup b_\perp\), and the second
is the separate inverse-coefficient statement.
Both follow from the change of variable ζ,
which has strictly positive derivative in
the open interval. The local H-limit in this
tube has transverse coefficients b_perp and
axial coefficient b_parallel. For instance,
the axial oscillating coordinate
\(v_n(t)=\int_{t_0}^t b_\parallel/b_n(u)\,du\)
converges locally uniformly to t−t₀ and has
exact constant flux \(b_\parallel e_t\). A
linear transverse coordinate has divergence-free
flux \(b_n(t)e_\perp\) with the arithmetic weak
limit. These three flux tests identify the local
H-limit by the oscillating test function/div-curl
argument. They can be used on any compact
subdomain of the core; its tapered interface
and endpoints have volume zero. Outside the
core the coefficients are fixed. Uniform
ellipticity at this **fixed** η gives compactness,
and locality identifies the unique piecewise
limit throughout the periodic domain.

For the periodic conductivity, the cell flux
of the minimizing affine-periodic fields is
divergence-free, so its cell-averaged scalar
product with e equals their energy. The
H-limit therefore gives convergence of the
effective tensors, by weak convergence of the
flux to that of the unique limiting corrector.
This argument does not require a convergence
rate uniform in η. It uses the standard
[H-convergence framework](https://doi.org/10.1016/j.matpur.2012.09.004)
and explicit laminate flux tests for this geometry.

In the limiting core the transverse coefficient
b_perp supplies the Robin end admittance; the
axial coefficient b_parallel is at most b_perp
and adds no worse axial taper charge than the
isotropic disk used in the cubic proof. There are
no axial cross terms. The same lower slicing
and upper trial thus apply. Since b_perp T→∞
for fixed f>0 and also for f=T⁻¹/³,
the finite Robin expression has transverse
coefficient asymptotic to π/(4T): its terminal
term dominates \(\mu/\tanh(pT)\), where
\(\mu\asymp\sqrt\eta\) and \(p\asymp\sqrt\eta\).
In other words the homogenized transverse
arithmetic mean retains a bridge on essentially
the **whole** edge at leading order, even for
small duty f with fT large. This proves the
second limit of (1). For each T with its
chosen f(T), take n(T) large enough that the
effective tensor is within T⁻² of the fixed-T
laminated limit. The asymptotic fine half of
(2) follows. This is an existence diagonal
limit, not a finite prescription for n(T).

## Reproduction and context

The [exact-count and scalar diagnostic](axial_layer_check.py)
reproduces the weighted volume identity and the approach
of the unweighted band lengths to f. It evaluates
selected scalar Robin weights but does not simulate
the homogenization or continuum PDE.

~~~sh
set -o pipefail
python3 -B axial_layer_check.py | cmp - axial-layer-check.txt
~~~

The [frozen log](axial-layer-check.txt) uses mpmath.
Classical background on oscillating coefficients
includes [Allaire (1992)](https://doi.org/10.1137/0523084).
The stated noncommutation is about this specified
coarse/fine axial distribution and high contrast;
it is not a general effective-medium formula for defects
or a priority claim.
