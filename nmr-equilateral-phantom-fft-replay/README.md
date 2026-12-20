# Independent FFT replay of triangle-phantom diffusion-NMR timing effects

Research draft, author self-checked; no independent review or raw scanner data. This is an independent **forward-model replay using published phantom parameters**, not a new experiment, fit, or quantitative validation of a scanner. [Demberg et al., Phys. Rev. E 95, 022404](https://doi.org/10.1103/PhysRevE.95.022404), [open manuscript Fig. 2](https://arxiv.org/pdf/2105.02627#page=22), used aligned equilateral triangular xenon phantom pores of side 3.4 mm, D₀=(37,000±2,000) μm²/ms, 0.32 ms short-pulse ramps, and vertical 121 settings (T,δ)=(270,3.36),(270,10.74),(270,35.79),(50,3.36) ms. They reported worse reconstruction for long pulses or short gaps. Their forward curves use a MATLAB eigenfunction/Bloch–Torrey approach; our Fourier method is independent and no original curve or data were digitized. We do not fit the uncertainty in D or simulate flow, T₂ relaxation, RF spoiling, field imperfections, pressure or aperture variations. The phase convention is (−q/2,q,−q/2); the figure sometimes shows the conjugate, irrelevant for absolute errors below.

## Forward results

Absolute change in normalized complex 121 signal compared with the analytic long-mixing instantaneous-pulse product at chosen q=2,4,6,8 mm⁻¹:

| T (ms) | δ effective (ms) | q=2 | q=4 | q=6 | q=8 |
|---:|---:|---:|---:|---:|---:|
|270|0 (model limit)|0.0003|<0.0001|<0.0001|<0.0001|
|270|3.36|0.0264|0.0111|0.0046|0.0040|
|50|3.36|0.2110|0.0497|0.0151|0.0081|
|270|10.74|0.0800|0.0314|0.0075|0.0073|
|270|35.79|0.2347|0.0687|0.0124|0.0062|

These timing effects exceed the observed 96→192 spatial-grid and roughly doubled-step discrepancy (<0.00021 over the table). This is a convergence indicator, not a certified numerical tolerance. At q=8 the longest pulse is not the largest error, so no monotonic assertion across all q. A separate small-q 11-signal diagnostic with rectangular-equivalent pulses gives apparent-to-true standard-deviation ratios 0.964, 0.927, 0.899 and 0.741 for the four nonzero-δ cases. That is a second-cumulant projection-width proxy, not edge-to-edge reconstructed size or a measurement. It illustrates why the [finite-pulse support theorem](../nmr-finite-pulse-support-rarity/README.md) can coexist with an apparent size decrease.

## Reproducible solver

Fold the rectangular period cell 3L by √3L onto the triangle using even reflection at its sides. In barycentric coordinates (a,b,c) reflection in a=0 is (−a,b+a,c+a), cyclically. Reflecting a violated side strictly decreases distance to the centroid and the reflection orbit is locally discrete. Translations of the reflection tiling follow by composition of mirrors on neighboring parallel horizontal (period √3L) and oblique rows (their horizontal sum is 3L). The Neumann heat on a triangle is free periodic heat on the even extension; the FFT heat multiplier thus implements reflecting walls, not a penalized barrier. For each trapezoid use Strang splitting in ramp/flat/ramp strata with phase amplitude evaluated at each substep midpoint. The ramp is 0.32 ms, flat duration δ−0.32, and total support δ+0.32, giving the effective exposure δ in the paper's convention. The first pulse starts at 0, middle is centered at T/2, and last ends at T. The test q values are numerical evaluations, not asserted to be the measured grid.

The ideal vertical characteristic function for height H=√3 L/2 is φ(q)=2[1+iqH−exp(iqH)]/(qH)², from the density 2(H−y)/H². The comparator is φ(q)φ(−q/2)². The first Neumann gap is 16π²/(9L²) [McCartin's triangle eigensystem](https://www.maths.tcd.ie/EMIS/journals/HOA/MPE/Volume8_6/539.html), giving instantaneous two-gap mixing operator envelopes 0.4912 and 0.00102 at T=50 and 270 ms respectively for nominal D. These are bounds rather than actual discrepancy. The width proxy uses spectral weights of the even periodic vertical coordinate: pulse averaging multiplies a mode's variance by 2(s−1+e^−s)/s², s=Dλδ; the covariance between two such rectangular pulses separated by gap G=T−2δ uses e^(−DλG)[(1−e^−s)/s]². Take the square root of (averaged variance minus covariance) divided by true variance.

Run python3 check.py | cmp - replay.txt with NumPy (roughly tens of seconds). Both numerical resolutions and the comparison with the analytic limit are already in the checker. No original scanner data are distributed.