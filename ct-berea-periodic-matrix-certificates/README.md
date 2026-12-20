# Simultaneous tensor bounds and voxel readouts on a periodic CT crop

Author self-check. This fixes the central 32³ part of the public Berea image and **periodizes that cropped box**. Coefficients are 1 and 1/1000; the original full 200³ binary image sets a one-voxel upper/lower label envelope before the crop is taken. The periodic tensor is not the previous 64³ outer-electrode response and is not a measured specimen. The goal is a single coupled Loewner certificate for every macroscopic load, not three unrelated axial bounds.

## Valid periodic fields

Fix three periodic conforming Q1 correctors. For every macroscopic vector e, use the corresponding linear combination of correctors added to the affine loading; the common energy matrix U bounds the true effective tensor K from above in Loewner order. The quadrature is exact: each cube with constant conductivity has the [face/body-diagonal Q1 energy identity](../ct-voxel-q1-diagonals-rt0-graph-preconditioner/README.md), and periodic face vertex adjacency represents the correct affine offset across the seam.

For the lower matrix use three periodic RT0 currents with exactly continuous normal traces and zero discrete divergence. Construct them from a periodic center graph and round them to integers, then route residual divergence to one plane, then one line, then one site by reverse cumulative sweeps in the three coordinates. The residual at the last site is zero because net periodic discrete divergence is zero; the checker confirms this exact cancellation, rather than relying on the floating residual. Each cell's vector component varies linearly along its normal direction, so the RT0 field is exactly divergence-free in the continuous weak sense. Let M map the three current-basis coefficients to their mean physical vector currents, and R be their exact complementary energy matrix. The mean is calculated, **not assumed to be the identity**. From the variational Cauchy–Schwarz inequality for arbitrary coefficients and load, or maximizing 2 eᵀM v−vᵀR v over current coefficients v, obtain the common lower tensor L=M R⁻¹ Mᵀ. The verifier checks positive definiteness and signs with exact rational principal minors and never relies on a numerical matrix inverse for a certified inequality.

If a read yields low, the primal upper matrix decreases by the local positive semidefinite contribution A_i; if it yields high, the complementary Gram matrix decreases by the local positive semidefinite B_i. Both are exactly additive for fixed trials over arbitrary disjoint cells. Write z_i=1 for a high reveal, S=R−sum z_i B_i and G=U−M R⁻¹Mᵀ. Then the updated box uses L_new=M S⁻¹ Mᵀ and U_new=U−sum (1−z_i) A_i; it stays nested in the original box in Loewner order.

## Convex trace and all-direction guarantees

Let T₀=R⁻¹Mᵀ. For any trial matrix T, completing a square gives

```
M S⁻¹ Mᵀ − (M T + Tᵀ Mᵀ − Tᵀ S T)
    = (T−S⁻¹Mᵀ)ᵀ S (T−S⁻¹Mᵀ) ⪰ 0.
```

Consequently the contraction W=G−(U_new−L_new) satisfies

```
W ⪰ sum_i [(1−z_i) A_i + z_i Tᵀ B_i T]
       − (T−T₀)ᵀ R (T−T₀).
```

No matrices are assumed to commute. Taking the trace gives the computable outcome-independent bound sum_i min(tr(A_i),tr(TᵀB_iT)) minus the penalty trace. For fixed T this ranks cells by those minimums. The checker searches only T=q T₀ on a small grid; it does not claim global design optimality. On the relaxed box 0≤z_i≤1, the best trace tangent over unrestricted T attains the relaxed minimum: at the minimizer z* take T=S(z*)⁻¹Mᵀ; the convex trace objective has exactly that supporting affine function, and the boxwise first-order conditions make each linear term minimal at z*. This is not a statement about the exact binary minimax, and a trace bound alone does not guarantee improvement in every direction.

For a genuine uniform guarantee instead set T=T₀, and for each proposed cell independently find any γ_i≥0 with A_i⪰γ_i G and T₀ᵀB_iT₀⪰γ_i G. Then W⪰(sum γ_i) G for **every** assignment to the chosen cells. These inequalities are checked exactly, with fractional versions of floating generalized-eigenvalue scores rounded down and verified. This more stringent condition can be very conservative if one possible outcome gives little evidence on a particular load.

## Fixed 32³ periodic numerical test

4,698 uncertain cells; one image, synthetic coefficient and band. The true nominal labels are used to evaluate, not rank, selected cells. All numbers are ppm of the initial trace gap or, where stated, the initial matrix gap G:

| Reads | Worst trace gain, conservative trace rule | Actual trace, conservative trace rule | Actual trace, sum-score heuristic | Actual trace, 12 random batches median | Uniform guaranteed shrink as a fraction of G (separate design) | Uniform actual shrink for sum-score heuristic |
|---:|---:|---:|---:|---:|---:|---:|
| 128 | 3430 | 17109 | 67952 | 9720 | 19 | 34820 |
| 512 | 4778 | 49990 | 140257 | 39933 | 42 | 95167 |

For 512 reads the heuristic's actual axis gains are 145,638, 210,990 and 95,679 ppm of each direction's original gap; the common Loewner test also checks oblique directions, so the last table column is not extracted from the three axial gains. The actual heuristic may improve substantially while outcome-independent all-direction guarantees remain much smaller. These are fixed-trial updates, and only 12 random batches per size are shown; they are not calibrated confidence intervals or evidence of general performance.

## Replay

Original [fixed PoreSpy ZIP](https://github.com/PMEAL/porespy/blob/f07cc80dd57355080866bb3489896a3e05626ddc/test/fixtures/test_berea.zip), with NumPy/SciPy. Exact archive and raw hashes are checked. Python integers and rationals certify field energies, and the toy checks 363 exact noncommuting tangent examples. No image data is copied here.

```sh
sha256sum -c SHA256SUMS
python3 toy.py | cmp - toy-replay.txt
OPENBLAS_NUM_THREADS=1 python3 check.py test_berea.zip | cmp - replay.txt
```
