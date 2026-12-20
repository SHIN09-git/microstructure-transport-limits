# Finite off-plane cohesive sensors: sharp deterministic sample and noise errors

Author self-check. Same stable scalar antiplane strip, known nonuniform top drive, positive decreasing visited cohesive laws, and fixed standoff h>0 as in the [sharp off-plane result](../cohesive-offplane-sharp-log-stability/README.md) and its [smoothness extension](../cohesive-hoelder-sharp-log-stability/README.md). This is **not** a mode-I crack experiment, a claim about randomized sensing, or actual instrument resolution. The new part is an exact finite-data lower bound allowing arbitrary deterministic adaptivity and the matching joint measurement-budget/noise upper bound for the ideal strip.

For regularity s=1 (Lipschitz), or s=m+α with m≥1 integer and 0<α<1, let the traced cohesive laws obey a fixed bound on their C^s norms (and the global small Lipschitz condition used for forward uniqueness). In sup norm on a fixed common visited jump interval, the worst-case error with at most N measurements and per-read deterministic absolute noise ε has the order

    max{N^(−s), [log(1/ε)]^(−s)},

for N large and ε small, up to aspect-ratio and prior constants. Interpret the second term as zero for exact point values. A uniform grid at one height attains the order, while the lower bound applies even if each point and height y≥h are chosen adaptively by a deterministic protocol. The common drive, both endpoint openings and tractions, and the mean opening and traction can all be exactly calibrated in the lower examples.

## Upper bound: no artificial infinite-sensor assumption

Use N uniformly spaced points at height h and subtract the known top-driven component. The remaining Fourier coefficients are r_n b_n with

    r_n= sinh(|n|(L−h))/sinh(|n|L) for n≠0,   r_0=(L−h)/L.

Thus r_n≤exp(−h|n|), and r_n^(−1)≤C exp(h|n|). The bottom coefficients are uniformly bounded in the class. For |n|≤N/4, the discrete Fourier coefficient aliases only the modes n+jN,j≠0, whose r-weighted absolute sum is ≤C exp(−3hN/4). Noise adds ≤ε to each coefficient. Invert and apply the finite-degree Jackson filter of the preceding smoothness result at cutoff pK≤N/4 (p depends only on s). Degree-K reconstruction of b and t=F_g−L b then has error

    C K^(−s)+C K² exp(pKh)[ε+exp(−3hN/4)].

Take K a sufficiently small fixed multiple of min(N,log(1/ε)); the noiseless case uses K proportional to N. The same graph-Lipschitz comparison as before converts bottom and traction errors into the asserted law error over the common visited interval; the estimator can equally choose an approximating point of the reconstructed opening graph. This upper bound uses finite samples throughout and not pointwise knowledge of the hidden jump.

## Exact sensor-budget lower bound

Fix the constant-plus-cosine driving experiment and stable affine descending baseline T_0, b_0 from the original strip result. Run a proposed deterministic adaptive algorithm on **exact baseline data** and list its at most N scalar off-plane sampling points. Choose M=N+4 independent smooth, even traction bumps with disjoint supports on one fixed compact subinterval of (0,π) away from its endpoints, together with their periodic even reflections. Use width proportional to 1/M, unit maximum, and common smooth bump shape. For any coefficient vector c, add the traction t_ε=η M^(−s)∑ c_j bump_j, and add b_ε=−L^(−1)t_ε to the bottom displacement. This is the exact linear incremental equilibrium relation at fixed drive.

Impose at most N homogeneous linear equations for zero change in the N sampled U values, and three further equations b_ε(0)=b_ε(π)=0 and mean(t_ε)=0 (which also fixes mean(b_ε)). The positive standoff evaluation operators are genuine linear functionals of b_ε. There is always a nonzero kernel since M>N+3; normalize max_j |c_j|=1. The constructed field has the very same exact observation sequence as the baseline, so *by induction* the deterministic policy chooses the same coordinates. No conclusion of this type is asserted for a randomized adaptive policy whose seed is unknown to the material construction.

The traction perturbation already vanishes in a neighborhood of both endpoints. Its absolute maximum is η M^(−s) by disjoint supports, and its C^s norm in z=cos x is bounded by Cη because these supports stay away from x=0,π. The induced bottom perturbation has uniformly regular z dependence: away from the endpoints apply L^(−1) Hölder smoothing from the previous result; near the endpoints its convolution kernel is a logarithmic periodic kernel plus a real-analytic correction, and the bump supports are at positive separation. More explicitly, on nonzero modes tanh(|n|L)/(G|n|) differs exponentially from 1/(G|n|), with the logarithmic kernel obtained from −2 log(2|sin(x/2)|); off the translated supports both are analytic locally. Evenness at endpoints gives analytic dependence on x² or (π−x)², hence on z near those endpoints, with derivative bounds O(η M^(−s)). Thus with sufficiently small fixed η the bottom graph remains strictly monotone in z and the modified traction graph is positive, decreasing and uniformly C^s in the visited opening interval. The exact endpoint and mean constraints are unchanged, and the graph admits the same type of globally Lipschitz extension; small-slope forward uniqueness therefore applies.

At a point of maximal |t_ε| the induced law differs from the affine T_0 at the *same* opening by |t_ε+2γ b_ε|, where γ=1/8 is the baseline slope magnitude. The positive-part estimate for L used earlier yields ||L^(−1)t_ε||∞≤(L/G)||t_ε||∞. At G=L=1 this lower-bounds the actual law difference by (1−2γ)||t_ε||∞=3η M^(−s)/4. The visit range is common because the endpoints are fixed and both traces are monotone. Thus no deterministic N-read algorithm uniformly beats order N^(−s), even with noiseless real-valued data and unrestricted adaptivity of coordinates. Separately the existing full-field p-band counterexamples apply with noise ε, and so do to this restricted observation protocol; taking the larger lower bound gives the claimed joint rate.

Run `python3 check.py | cmp - replay.txt` for the sample/corrector dimension and same-jump lower factor. The exact lower-bound construction is a linear-algebra existence argument, not a realization of real sensor offsets.
