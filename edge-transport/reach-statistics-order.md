# Full-word statistics order for conductivity at a known reach scale

Research draft, mathematical continuum. Let d≥3, and D_k be the
supremum of total variation between full binary word laws at at
most k prescribed real offsets, over all offset tuples, using a
uniform common origin. Fix a nonzero comparison noise tolerance
nu<1. For periodic binary structures with common two-sided
C² reach≥rho, a sufficient order for certifying a relative
conductivity factor 1+epsilon from D_k≤nu is

    k ≥ C_{d,nu} (rho^d epsilon)^(-1) log(2/(rho epsilon)).

This bound is uniform in contrast. In the reverse direction, for all
small rho,epsilon there exist two smooth structures with that reach
floor, using a common sufficiently high scale-dependent constituent
contrast, such that their normal conductivities differ by a factor
greater than 1+epsilon but D_k≤nu for every

    k ≤ c_d nu (rho^d epsilon)^(-1).

Thus the two orders match apart from a logarithm at a fixed positive
noise tolerance. These are all-word distinguishability bounds; k counts
the length of a word, not the total number of measured offsets, sample
complexity or the number of moments available in a typical experiment.
There is no claim that a small set of order-k correlations suffices.
Neither a noiseless lower bound nor fixed-contrast sharpness is claimed.

## Upper: full-word overlap and contrast-uniform volume stability

For completeness the rounding argument underlying the earlier
[reach and word inversion note](https://github.com/SHIN09-git/microstructure-transport-limits/blob/9cefaee2f908d0b9000900ab181b9bfe9f9a0f4c/edge-transport/reach-transport-inverse.md)
extends verbatim in d. Round each phase map to an n^d cubic grid
by majority. The combined phase L¹ error q is at most C_d P/n,
where P is the sum of the perimeters, by averaging mismatch over
pairs within each grid cube and the BV translation inequality.
Each perimeter is at most C_d/rho, by fitting a half-reach
normal tube of volume at most one. Select n≥C_d k/(rho(1-nu))
with comparable size, so kq≤(1-nu)/2. At grid-vector offset tuples
the grid laws equal the grid-cell anchored laws with a uniformly
random cell; the common origin coupling to the original maps
changes TV by at most kq. Every rounded tuple therefore has
overlap at least (1-nu)/2.

Let m_0 be the minimum phase mismatch across the possible discrete
translations. For one anchor in the first grid and one in the second,
k independent uniform grid offsets produce identical words with
probability ≤(1-m_0)^k. Union over the n^d anchors of the second,
then average over first anchors. Since overlap of the two word
distributions for any tuple is no more than the mass of first words
that occur at all in the second, this gives
(1-nu)/2 ≤ n^d (1-m_0)^k. Hence some grid translation of the
original maps has mismatch at most

    Delta ≤ q + [d log n + log(2/(1-nu))]/k.

This uses only translation invariance and the complete word laws;
the origin is not a registered new input. Now apply the
[linear volume stability theorem](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f71346bf53ebd9a7e0b7dcb26c454c643fa8264b/edge-transport/linear-volume-stability.md)
once Delta is a sufficiently small multiple of rho^d epsilon. It
gives the displayed order. Translation does not affect K.

## Lower: a continuously sensitive, localized aperture family

Use the smooth wall, pore and aperture family W_b in the fixed
[reach-power counterexample](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c6a5decd2c78174e17216f88303d05d560410bad/edge-transport/reach-power-sharpness.md),
with scaled variables s=x/r,z=y/r. For b in a fixed compact interior
interval, both reaches are at least c r and phase change upon
b→b+t is confined to a fixed bounded scaled set. The signed level
function s²/L²+zeta(|z|-b)-1 has nonvanishing gradient there. Its
smooth b dependence yields compactly supported smooth flow maps
from the high domain at b to those at b+t by extending
-∂_b F grad F / |grad F|² in a level-set neighborhood, with a cutoff.
The outward wall velocity out of the high phase is ∂_b F/|grad F|≥0,
strict on a nonempty open curved patch. In particular
Delta≤C |t|r^d for small t, by integrating the speed on a compact
bounded-area portion of the scaled boundary. Unlike changing
wall thickness option, this change is local in all d directions.

Consider the full scaled high conducting pore, joining the two
half-spaces as in that note. In the truncated cell of length 2R
where R=1/(2r), the degenerate e_x load has constant Dirichlet
data ±1/2 on the distant faces after odd symmetrization, and
Neumann wall. Let the minimized scaled energy be E_R(b).
It converges to E_infty(b)=Cap_b/2, positive and finite.
For fixed b, the minimizers converge in gradient on compact
patches up to the smooth pore wall (local weak H¹ convergence
from the capacity proof, followed by homogeneous Laplace
interior/Neumann regularity on fixed local patches). Oddness
fixes additive constants and uniqueness of the finite-energy
pore minimizer ensures the same limit for each subsequence.

The aperture shape derivative strictly increases this energy.
Pull back from the b+t geometry via the compact flow. Its first
variation is the harmonic stress traction paired with the
flow velocity. Since the entire pore wall has zero normal
flux, the formula is

    E_R(b+t)-E_R(b) = t ∫_wall |grad V_R|² v_n dS + O(t²),

where v_n is the outward normal velocity and V_R is the old scaled
potential. The remainder constant is uniform in R, by bounded
derivatives of the compact flow, uniform reference energy bounds
and completion of the square in the Laplace variational energy.
The compact support means far Dirichlet boundaries are unaltered.
The derivative converges to that of the infinite minimizer.
This limit is strictly positive: otherwise the tangential
gradient would vanish on a nonempty open moving patch; its
normal derivative vanishes by insulation. The harmonic potential
would have constant trace and zero flux on that patch, and
extension by the same constant across it would be weak harmonic
and then harmonic across. Unique continuation in the connected
pore would force both exterior potentials to be equal, a
contradiction. Thus for all large R and all sufficiently small
t>0 the scaled energy gap is ≥c t, while the baseline energy
is bounded above and below by positive constants. This achieves
a linear relative difference at variable t, uniformly in sufficiently
small r, rather than merely a strictly larger limiting capacity at
one fixed aperture change.

## Common positive contrast and statistics ambiguity

For fixed r and t, convergence as eta↓0 from positive low
conductivity is variational. Choose one positive eta small enough
for both samples to differ from their insulated energies by less
than a fixed small multiple of t r^(d-2). This is legitimate
because the contrast is allowed to vary with the scales; no
uniform relation with epsilon is required for the lower theorem.
It gives a normal conductivity ratio ≥1+c' t, with base and
edited energies of scale r^(d-2). Fix t a sufficiently large
constant multiple of epsilon. Put r=rho/c (or any fixed comparable
choice) for the guaranteed reach floor. The phase mismatch obeys
Delta≤C epsilon rho^d. For every tuple of k offsets, use the same
uniform spatial origin for both media; the union bound on differing
labels gives D_k≤k Delta. Hence when k≤c_d nu/(epsilon rho^d)
the observations cannot exclude this more-than-(1+epsilon)
relative gap. If the data are modeled as a noisy full array of
word distributions centered at an arbitrary array, the pair's
midpoint is one such array within half their mutual tolerance.
No algorithm with those accuracy assumptions can certify a
smaller interval for both. This lower construction does not assert
that high-order positive correlation formulas rather than full
word distributions follow a comparable noise model in instruments.
