# The kinetic two-point function is visible at quadratic order but insufficient at cubic order

Analytic note and rational certificate, author self-check. For the general Robin spectral forward framework see [Grebenkov (2019)](https://doi.org/10.1063/1.5115030). This extends the [periodic interface scale law](../pitt-periodic-interface-patch-scale/README.md) for a planar half-space with constant D>0, uniform reservoir step and periodic Robin rate k=k0+ηq, where q is a real bounded mean-zero coating modulation. All formulas here are in the **positive-real Laplace** response for the ideal model; no assertion about experimental sensitivity to the small certified contrast or real manufacturing conditions. The explicit homometric masks below are elementary cyclic difference sets, not a priority claim about those patterns.

## Quadratic readout

Let T_s be the half-space surface transfer with Fourier multiplier sqrt(D)*sqrt(s+D|ξ|²), G=(T_s+k0)^(-1), and g=T_s(0)/(T_s(0)+k0). The exact flux deficit is η² g² <q,(G^(-1)+ηq)^(-1)q>. Hence for every fixed s>0,
```
W_η(s)=W0(s)−η² g² Φ_q(s)+η³ g² J_q(s)+O(η^4),
Φ_q = <q,Gq>,
J_q = ∫ q (Gq)² .
```
The second coefficient is controlled by exactly the sums of powers |qhat(ξ)|² within each shell |ξ|². Conversely, if the exact quadratic coefficient is known for all positive s (meaning a small-contrast derivative is available), those shell totals are determined. Indeed
```
1/(k0+sqrt(D)*sqrt(s+D u))
 = ∫_0^∞ exp[−t(s+D u)] h(t) dt,
h(t)=sqrt(D)/(2 sqrt(π) t^(3/2))
     * ∫_0^∞ v exp[−k0 v−D v²/(4t)] dv > 0.
```
This follows by integrating e^(−v[k0+sqrt(D) sqrt(s+D u)]) over v and using the elementary subordination identity for e^(−a sqrt(s)). So the observed Φ is the Laplace transform in s of h(t) times the Laplace transform of the shell-power measure in D t. Uniqueness twice gives that measure; no recovery of Fourier phase or stability is claimed. In more than one tangent dimension even individual quadratic powers within a shell are not separately determined.

## Exactly matching histograms and two-point functions, different cubic output

On one tangential circle of period 2π, split the period into 12 equal intervals. Let A={0,1,4,6}, B={0,1,3,7}, and q=indicator of the selected intervals minus 1/3. Both have the identical histogram. Their **directed cyclic difference multiplicities** modulo 12 agree (0 has count 4, 6 has count 2, all others count 1). Under interval lifting this means |qhat(n)|² agree for every integer n, equivalently the entire continuous two-point functions agree, not merely autocorrelations at sampled shifts. All s therefore have the same quadratic coefficient; equality actually holds for the second coordinate-resolved spectrum as well in this one-dimensional case.

At s=1, D=k0=1 the cubic quantities satisfy J_A−J_B<−10^−4. The independent integer/Fraction certificate below bounds the full continuous Fourier triple sum, not just a discrete 12-point impedance:
```
qhat(n)= [sum_(j selected)(exp(−2π i n j/12)−exp(−2π i n (j+1)/12))]/(2π i n),
c_n=qhat(n)/(1+sqrt(1+n²)),
J_N = Σ_(|n|,|m|≤N) c_n c_m qhat(−n−m).
```
Use N=256. From |qhat(n)|≤4/(π|n|) and |G_n|≤1/|n|, the L² Fourier tail of Gq is bounded by (11/10)/(N^(3/2)). Also ||Gq||₂≤||q||₂/(1+sqrt2)<1/5 and ||q||∞=2/3, so |J−J_N|≤(4/15)(11/10)/4096. All roots of unity in the finite sum have real/imaginary coordinates among 0, ±1, ±1/2, ±sqrt(3)/2; their rational enclosures, π via the alternating Machin formula, other square roots via exact integer squares, and truncation to an integer scale Q=10^12 are verified in the checker. The rounded Fourier powers c_n incur absolute error ≤5/Q each, and qhat≤3/Q error. With Σ|c_n|<5, the explicit finite-sum rounding bound used is e(10+e)+(3/Q)(5+e)² where e=2N*5/Q. Together these certify a strict sign even after both independent series tails.

For a concrete strictly positive rate choose η=1/1000. The omitted term in the resolvent quadratic form after first order in η has absolute bound η²/[81(1−|η|/3)] for either mask, since ||q||₂²=2/9, ||q||∞=2/3 and ||G||≤1/2. After multiplying back by η²g², the sum of those two fourth-order bounds is smaller than the certified cubic difference. Hence the exact continuous-model fluxes differ even for this finite η. The resulting numerical gap is tiny and is a mathematical witness, not a proposed instrument test. It shows why checking the complete two-point coating statistics and mean reactivity cannot replace higher spatial information.

## Replay

Run `python3 check.py | cmp - replay.txt`. It uses only Python standard library exact integer and Fraction arithmetic for the main sign certificate.
