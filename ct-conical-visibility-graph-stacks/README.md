# When an angular Fourier cone retains the sharp graph-stack transport rate

Research stage, author-side proof and replay; ideal periodic Fourier observation, not a scanner validation. In the registered separated graph stacks of the [phase-image theorem](../ct-blurred-stacked-layer-minimax/README.md), suppose the observed frequencies include a fixed open cone around the vertical axis:
```
(k,n) ∈ Z²×Z,   |n| ≥ a||k||∞,
```
including DC, for fixed finite a>0. The cone may be arbitrarily narrow but fixed. With an ideal frequency cutoff ||(k,n)||∞≤Q, the same sharp worst-case transport error Θ(Q^{-(2beta−1)}) holds as for fully visible low modes. With fixed Gaussian convolution and l² additive error δ in the visible Fourier data, the same sharp Θ((log(1/δ))^{-(beta−1/2)}) holds. This applies to finite positive scalar conductivity and to fixed-viscosity no-slip Stokes mobility, in their respective prior graph classes, including beta=2 (C^{1,1}) and the fixed noninteger exponents beta>2 treated there. Conversely, losing the entire nonzero vertical axis cannot in general be compensated by measuring every off-axis coefficient for no-slip mobility with at least two channels: an explicit flat pair below is exactly nonidentifiable. We do not infer that losing even one axial frequency is fatal.

The key is not an analytic continuation of the full Euclidean X-ray transform. Knowing a common open registered phase band lets us recover the missing finite block of vertical modes for each low horizontal frequency from *a linearly wider, still finite* block of visible vertical modes. Standard [torus spectral inequalities of Egidi–Veselić](https://arxiv.org/abs/1609.07020) provide the finite-exponential cost; the weighted finite-band construction and its combination with the transport rates below are the statements here. See [Quinto](https://doi.org/10.1137/0524069) and [Caro–Dos Santos Ferreira–Ruiz](https://doi.org/10.1016/j.aim.2014.08.009) for distinct Euclidean limited-data results. No classification of real X-ray rays or claim of experimental coverage is made.

## 1. Finite-band recovery using the registered empty difference band

Use unit torus coordinates, normalized Lebesgue measure, and phase difference f from two candidates. On a fixed open vertical anchor band J centered at z0, f is identically zero for every horizontal point. Uniform graph endpoint registration/gaps supply this open band in the chosen prior; a single known plane with no common positive margin is not enough for this argument. For each horizontal Fourier mode k write g(z)=f_k(z), so g|J=0. Fix a smaller interval J' about z0 compactly within J. Let
```
w_N(z)=cos^{2N}(pi(z-z0)),   u=P_L g,   W=P_L w_N P_L,
```
where P_L projects onto vertical frequencies -L,…,L; w_N has degree N and 0≤w_N≤1. There are fixed 0≤r<s≤1 such that w_N≤r^N outside J and w_N≥s^N on J'. The one-dimensional spectral inequality gives ||u||_{L²(J')}² ≥ exp[-C_0(1+L)] ||u||²: periodically extend this fixed interval as a thick set, and apply the single-box L² torus theorem to degree L, absorbing constants. Hence on the projected range W≥ s^N exp[-C_0(1+L)] I and has a bounded inverse.

Because multiplication by w_N cannot move a vertical frequency by more than N,
```
W u = P_L(w_N g) - P_L w_N (P_{L+N} - P_L)g.
```
The first term has norm ≤ r^N ||g|| because g vanishes on J. Only the *measured* high block is in the second term, whose norm is at most that block's l² norm; no uncontrolled high-frequency tail is truncated there. Thus
```
||P_L g|| <= exp[C_0(1+L)] (r/s)^N ||g||
             + exp[C_0(1+L)] s^{-N} ||(P_{L+N}-P_L)g|| .
```
For horizontal ||k||∞≤q, take the same L=max(p,ceil(aq),1), then N=ceil(B(1+L)) with B fixed large enough that the first factor ≤exp[−(1+L)]. All frequencies in the high block are visible since |n|>L. Squaring and summing over these k (or taking the direct-sum operator norm) bounds the missing set of low vertical moments |n|≤p by C exp(−c q)||f||₂+ C exp(Cq) times the measured high-block discrepancy. The full used box lies inside ||(k,n)||∞≤Cq. Exact noiseless cone data on all frequencies consequently identify the ideal phase: for each k, the unmeasured block is a finite trigonometric polynomial vanishing on J when its visible complement is zero. This uniqueness statement uses the registered prior and is not about compact support in Euclidean space.

For an exact visible cutoff Q choose q a sufficiently small fixed multiple of Q; the high block vanishes for indistinguishable pairs, leaving exponentially small horizontal low-space moment discrepancies. For Gaussian noise choose q a sufficiently small fixed multiple of sqrt(log(1/δ)). On the used box deblurring costs at most exp(C_σ q²), and the Remez/matrix cost exp(Cq) is weaker. With two candidates fitting the data, their visible blurred discrepancy is at most 2δ. Both error terms are negligible compared with any fixed inverse power of q. This establishes a deterministic diameter bound, not a numerically conditioned recipe at large Q.

Recover the transport diameter using the earlier signed stress pairing, not a generic phase-image L² stability bound. The full first p vertical moments plus DC have bounded smooth inverse in the separated graph prior. For their difference G, the horizontally low part just obtained is exponentially small even in C², by finite-band norm conversion. The Hölder high-pass bounds and the nonlinear thin-strip comparison therefore apply without changing any power. At beta=2 the relevant Zygmund stress estimates are established separately for [conductivity](../ct-stacked-c11-endpoint-imaging/README.md) and [Stokes](../ct-porous-stokes-c11-endpoint/README.md). Taking any prior-consistent candidate (or an arbitrarily good fit with constants enlarged) is sufficient for the upper estimate; no polynomial reconstruction time is claimed.

The matching lower bounds use, unchanged, the pairs with one moving wall of equal amplitude and horizontal frequencies m and 2m and identical wall-height distribution. Their difference has no horizontal mode below m. Use m>Q for cutoff and m comparable to sqrt(log(1/δ)) for Gaussian. Observing a subset of the previous larger data set cannot distinguish that pair more accurately; transport changes by a nonzero constant times m^{1−2beta}. Constants may depend on a, anchor width, viscosity or phase coefficients, and prior class. No assertion is made for cones shrinking with noise/resolution.

## 2. Irremovable obstruction when the entire nonzero vertical axis is absent

Take two flat registered fluid channels centered at z=1/4 and 3/4, of respective thicknesses (1/8,1/8) in one candidate and (3/16,1/16) in the other. Both have pore volume 1/4, uniformly separated planar walls, and the same open solid anchor about z=0. They are horizontally invariant, so **every** coefficient at k≠0 is zero; DC is identical. Thus any readout missing the entire nonzero axis k=0 sees exact equality, even after any known scalar Fourier blur, despite two distinct permeabilities. Planar Poiseuille flow gives horizontal mobility (sum H_i³)/(12mu), so the wider/narrower pair has exactly 7/4 the mobility of the equal pair, in every tangential direction. For scalar conductivity with fixed positive isotropic phases and these flat profiles, that argument does **not** yield a counterexample: the layered tensor is determined by total fraction. For a single flat fluid channel the same-volume counterexample also does not work. 

## Reproduction
Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The checker verifies finite convolution support and the exact Poiseuille example, not a PDE simulation or a new proof of the cited spectral inequality.
