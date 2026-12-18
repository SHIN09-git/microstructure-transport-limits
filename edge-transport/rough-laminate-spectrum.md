# Zero-mean roughness leaves a signed, spectral conductivity bias

Research draft, periodic two-phase model, not fabrication or equipment.
Start from a high slab of fraction p∈(0,1) with flat parallel
interfaces in a unit d-dimensional cell (d≥2). Its scalar constituent
conductivities are 1 and eta∈(0,1). Replace just one interface
s=s_0 by s=s_0+u(y), u(y)=t psi(y/ell), where ell=1/n for integer
n→infinity, psi is a fixed smooth 1-periodic mean-zero function
in d−1 dimensions and t/ell→0. The other interface stays flat.
The phase volume and every constant reference-face shape observation
are exactly conserved. A common positive reach prior can also be
preserved by taking t/ell² bounded sufficiently small and using
the original fixed slab thickness. The theorem does not require
interpreting this periodic perturbation as experimental randomness.

Let A=p+(1-p)eta be the flat tangential conductivity and
H=(p+(1-p)/eta)^(-1) the flat normal conductivity. For the rough
effective K and any unit tangent e, Fourier coefficients psi_hat(m)
of psi give

    A - e·K e =
        [(1-eta)^2/(1+eta)] (t²/ell)
        Σ_{m≠0} (2pi m·e)^2 / |2pi m| |psi_hat(m)|² · (1+O(r_*)),

    K_nn - H =
        [H²(1-eta)^2/(eta(1+eta))] (t²/ell)
        Σ_{m≠0} |2pi m| |psi_hat(m)|² · (1+O(r_*)),

where r_* = t/ell + exp(-c/ell), with constants for fixed psi
and slab thickness *independent* of constituent contrast.
If the tangential sum vanishes, the tangential shift is exactly
zero by the same variational calculation (then the medium is
invariant in that load). These are directional quadratic forms:
off-diagonal tensor entries are not inferred from them. The
half-order spectral weights explain a systematic transport bias
even for mean-zero roughness; variance or RMS height alone does
not determine its size. This refines the scaling of the
localized-bump upper/lower mechanism and is not needed for other
matching-cut examples.

## Exact pullback cancellation for a tangential field

Flatten the upper interface by T(y,s)=(y,s+v(y,s)) with
v(y,s)=u(y)zeta((s-s_0)/ell), zeta a fixed smooth cutoff
equal to one near zero. Leave the other interface untouched.
Write a=grad_y v and b=∂_s v; ||a||+||b||=O(t/ell). Under
this periodic affine-load preserving change of variables, the
pulled-back conductivity is sigma_0 times the block matrix

    [(1+b) I,            -a;
             -a^T, (1+|a|²)/(1+b)].

It differs multiplicatively from the reference sigma_0 I by
1+O(t/ell), uniformly in eta. In a reference tangential
constant field e, its direct energy is exactly A:
the additional term is ∫sigma_0 b, zero by the tangential
mean of u. The linear forcing on a periodic scalar correction
phi is ∫sigma_0 [ b e·grad_y phi - (a·e)∂_s phi ].
Its volume divergence vanishes separately in each reference
phase (a and b are mixed derivatives of v). By integration
by parts it equals, up to an irrelevant sign,
(1-eta)∫_{s=s_0} ∂_e u phi. Minimizing the full quadratic
therefore subtracts the squared dual norm of this forcing
for the pulled-back energy. Replacing the norm by its
reference counterpart causes only a multiplicative 1+O(t/ell)
error by uniform form comparison; no isolated O(t³)
remainder unrelated to the spectral sum is used.

For a nonzero horizontal Fourier mode k of length q, let Z
be the interface value of phi. In reference two half-spaces
the minimum energy at given Z is (1+eta)q |Z|²:
the minimizers decay exp(-q|s-s_0|). In the periodic flat
laminate the same coefficient is multiplied by 1+O(exp(-c q)),
uniformly in eta. To see this lower-sandwich by keeping two
fixed-length adjacent flat intervals, releasing the other
endpoint as Neumann; the energies are sigma_i q tanh(q a_i)
times |Z|². Upper-sandwich by decaying functions with smooth
cutoff within those intervals, or exact zero terminal trace
(coth(q a_i)); extend by zero over the rest. Both have
exponentially small relative difference. Maximizing the
mode-wise forcing against energy gives
(1-eta)² Σ (k·e)² |u_hat(k)|²/[(1+eta)q] up to the uniform
exponential multiplier. The wavenumbers k=2pi n m give
the first asserted expression.

## Exact dual cancellation for normal conduction

For unit normal load the flat maximizing flux is the
constant H n, n being the last coordinate vector. Use the
complementary form in the *reference* solenoidal space after
pullback (equivalently, use directly the variational dual of
the displayed pulled-back coefficient). Its inverse applied
to H n is exactly H/sigma_0 (a,1+b), so the perturbing cross
term is linear in grad v. The direct complementary value
at the old flux is unchanged, again because ∫sigma_0^(-1) b=0.
The reference term is stationary against all solenoidal
corrections Q, including their means: (sigma_0^(-1)H n)
is the original affine-plus-periodic ideal gradient. The
forcing from the perturbation against Q equals, by conservation,
up to sign H(eta^(-1)-1)∫_{s=s_0} u Q_n. Maximizing subtracts
the positive quadratic reciprocal cost and adds the squared
dual norm of this forcing (the direct complementary value
is H). Inverse forms likewise change only by 1+O(t/ell).

To compute the reference cost of a mode with normal trace
Z at that interface, eliminate its tangential flux using
divergence zero. For normal amplitude Q_n(s), the minimum
tangential magnitude is |Q_n'(s)|/q by the Fourier divergence
condition. Thus the cost per normal interval is the
reciprocal conductivity times
∫ (|Q_n|²+|Q_n'|²/q²) ds. Matching only the normal trace at
the interface, its total half-space coefficient for Z is
(1+eta^(-1))/q; using the same short intervals and
tanh/coth bounds gives the same uniform exponential error
in the flat laminate. The mode gain is therefore
H²(eta^(-1)-1)² q |u_hat(k)|²/(1+eta^(-1)) up to the
multiplicative errors, which is the second formula. Fourier
complex conjugate modes account for the usual Parseval
normalization without any extra factor. Since
H/eta = 1/[(1-p)+p eta] is bounded for fixed p, the
normal relative bias does not secretly lose a power of
contrast.

## Interpretation and a simple calibrated spectrum

For the sinusoid psi(y)=cos(2pi y_1) in unit Fourier
convention, the nonzero coefficients are 1/2 at ±e_1.
The normal sum and the tangent e_1 sum are both pi,
and a tangent perpendicular to e_1 has zero sum. A symmetric
random choice of sign of the sinusoid leaves the quoted leading
bias unchanged while its mean height is identically zero.
At t proportional to ell² the characteristic bias has order
ell³ even with a common reach floor. In a real material,
measuring a height spectrum, calibrating labels, and verifying
the phase-interface model are separate experimental questions.
