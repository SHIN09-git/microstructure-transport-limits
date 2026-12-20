# Equal laminate power does not force equal nonlinear angular pin energy

Research note, author checked, not peer reviewed. For the [static periodic planar AT2 pin](../angular-law-planar-at2-pin/README.md), the [quadratic weak-contrast angular response](../weak-contrast-planar-pin-angle-spectrum/README.md) sees the power spectrum and loses phase. This note shows that the loss of phase is **specific to that order**. There are pairs of real smooth laminate profiles with the same power at every Fourier index whose cubic response differs for sufficiently large fixed λ and for a range of actual oblique angles. This does not give full nonlinear phase recovery, and says nothing about elastic propagation loads or instruments.

Use b_1(x)=cos(2πx)+cos(4πx) and b_2(x)=cos(2πx)+sin(4πx), with a_i=1+ε b_i. The quadratic angular coefficients agree identically. Write C_(3,i)(c,λ) for the exact cubic coefficient of the pin energy as a function of ε at zero. At the averaged oblique endpoint,
```
C_(3,1)(1,λ)−C_(3,2)(1,λ) = 3/8 + O(λ⁻²),   λ→∞.
```
For each sufficiently large fixed λ, the difference is positive also on a nonempty one-sided interval c<1 near 1. The two finite-contrast exact energies are therefore different for every sufficiently small positive ε at each such fixed actual angle. The exactly parallel fixed-registration value is a different observable and is not used.

## 1. Analytic expansion commutes with the long-length limit here

Fix either smooth bounded seed b and complex ε in a small fixed disk, e.g. |ε|∥b∥∞<1/10. Work in physical x to avoid any complex coordinate transforms. Let a=1+ε b, B=mean(1/a), and m_B f=mean(f/a)/B. The branch of the periodic impedance z near the homogeneous long-length limit solves
```
z' = τ (a−z²/a),   τ=1/λ,
mean(z²/a)=mean(a)=1.
```
Write z=C+φ, with mean φ=0 in x. A uniform analytic branch enforces the compatibility condition by
```
C=−m_B φ + sqrt(1/B−m_B(φ²)+(m_B φ)²).
```
Choose the square root near 1. The remaining equation is
```
φ=τ P(a−(C+φ)²/a),
```
where P is the bounded mean-zero periodic primitive of a mean-zero function (the argument has mean zero exactly). For |τ| small uniform on a slightly smaller fixed closed ε disk, iteration is a contraction in a small complex L∞ ball: the right side is O(|τ|) and is Lipschitz there with constant O(|τ|), using positivity of the real reference to keep the square-root argument away from 0 and the denominators bounded. Iterates are analytic, convergence uniform on compact analytic parameter disks, and hence the solution and its bounded remainders are analytic in (ε,τ). In particular z=B^(-1/2)+O(τ) and its even part is B^(-1/2)+O(τ²) uniformly there by the analytic power series and a fixed disk in τ.

For real ε and τ>0 this solution is positive bounded and integrating its signed logarithmic slope gives the decaying branch on the left. Replacing τ by −τ gives the positive impedance for the right. Their even average is the exact pinned energy E_λ(x); integrating in x gives the c=1 averaged endpoint F_ε(1). Thus as an analytic function of ε it equals
```
[mean(1/(1+ε b))]^(-1/2) + O(λ⁻²)
```
uniformly on a fixed positive ε circle. Cauchy's coefficient formula transfers the same O(λ⁻²) rate to its cubic coefficient. In contrast, a real pointwise limit alone would not justify interchanging this coefficient with λ→∞.

## 2. The cubic moment and transfer to a true oblique angle

Expansion at zero mean gives
```
B = 1+ε² mean(b²)−ε³ mean(b³)+O(ε⁴),
B^(-1/2)=1−(ε²/2) mean(b²)+(ε³/2) mean(b³)+O(ε⁴).
```
Orthogonality gives mean(b_1³)=3/4, mean(b_2³)=0. Thus their endpoint cubic difference has the displayed positive limit (all preceding orders coincide, with the quadratic equality valid at any fixed λ and c).

For completeness the cubic coefficients are continuous as c→1 from below for a fixed λ. In the zero-trace perturbation formula from the angular-spectrum note, the operators and forcing have uniform bounds over c∈[0,1], so F_ε(c) extends to an analytic function in a fixed disk in ε, uniformly bounded on smaller disks. For each real ε in a neighborhood of zero, the endpoint variational argument shows F_ε(c)→F_ε(1) as c→1−. Uniform complex boundedness upgrades this to convergence of each Taylor coefficient: every sequence c_j→1 has a locally uniformly convergent analytic subsequence (by Cauchy estimates and diagonal compactness); the real convergence and identity theorem force its analytic limit to be the endpoint function. Cauchy's coefficient formula proves the desired convergence and thus positivity of the cubic difference for true oblique c sufficiently near 1. The result is existential in λ and c and does not specify what contrast/angle instrument resolution would detect the difference.

## Replay

Run `python3 check.py | cmp - replay.txt`. Exact complex Gaussian rational Fourier convolution verifies the two equal power spectra, their distinct third moments, and the cubic binomial coefficient. The analyticity argument, not the replay, controls the order of limits.
