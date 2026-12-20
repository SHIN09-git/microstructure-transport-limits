# Fourier residual verification of the checkerboard logarithmic law

Author-checked continuum numerical diagnostic and one rigorous rational anchor, not independently reviewed or experimental. The analytical [checkerboard result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c4a76125a2bcd8dc1ac05a82dbadc5a95276dbfb/logarithmic-brinkman-checkerboard/README.md) gives k~(2/π)log α/α. This reproducible computation tests how rapidly the leading expression approaches the exact model and avoids sampling the discontinuous coefficient on a collocation grid.

## One certified value, and the observed finite-contrast effect

An exact interval calculation gives

    α=32: 0.066416826 ≤ k ≤ 0.066427739.

A separate matrix-free Fourier benchmark reaches α=262144. At that point the computed normalized kπ α/(2 log α) is approximately 0.819–0.821. The small estimated relative residual gap of 0.2% is far smaller than the roughly 18% difference from the leading asymptotic. At α=32 the leading term happens to be much closer and that accidental agreement is not monotonic over the displayed range. Only the α=32 rational enclosure is a roundoff-certified numerical interval; the extended table is a floating diagnostic, not a proof of any next-order asymptotic.

## Continuum Galerkin and residual enclosure

Use the fixed-flux stream representation u=y+s with s periodic and mean zero. The resistance is the minimum of

    J(s) = ∫ |Δs|² + α∫ χ |e_y+∇s|²,

where χ is the exact odd-square indicator. The Fourier coefficient of the half-period sign function is −2i/(π n) for odd n and zero for even n. Since χ=(1−sign(x)sign(y))/2, multiplication by χ is a separable Fourier convolution plus half the identity, not coefficient collocation. The benchmark pads each one-dimensional convolution before cropping, and solves the finite positive system by conjugate gradients with diagonal preconditioner |k|^4+(α/2)|k|².

For any finite Fourier trial, let g=χ(e_y+∇s) and let R=Δ²s−α div g. With k=2πn the true minimum lies between J(s)−∑_(k≠0)|R̂(k)|²/|k|⁴ and J(s). This follows by completing the quadratic variation with coercivity by ∥Δ·∥₂² (unit H⁻² residual bound); it does not require the trial to be an exact finite minimizer. Compute low residual frequencies exactly in principle, then on the omitted square modes |k|≥2π(M+1) the trial's Δ² term vanishes and the missing residual is bounded by

    α²/(2π(M+1))² [∫ χ|e_y+∇s|² − ∑_(|n_i|≤M) |ĝ(n)|²],

using Parseval and χ²=χ. Reciprocation then gives the mobility bounds.

## Reproduction and arithmetic

* `python3 cert.py | cmp - cert.txt` uses only the standard library. The trial coefficients are explicit rounded integer multiples of i/10⁹ enforced odd under negating the whole index, so s is real. Exact rational interval arithmetic evaluates the Fourier expressions and the analytic high-mode tail, using bounds on π from Machin's alternating-series formula. The arbitrary choice of trial cannot compromise the enclosure.
* `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmark.py` uses NumPy and SciPy. Compare the numerical table in `benchmark-sample.txt` to tolerance; last digits and CG iteration counts can differ by library/version. The printed lo/hi columns are the analytic enclosure expressions evaluated in ordinary floating arithmetic, not outward-rounded certificates.

No rounding of corners, pores, particles or physical instrument is used in this diagnostic.
