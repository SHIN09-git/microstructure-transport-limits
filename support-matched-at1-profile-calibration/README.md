# Oppositely pinned AT1 profiles calibrate length without reading a zero-flux tip curvature

Research note, author checked, not peer reviewed. In the one-dimensional damage-only AT1 equation, a single fully resolved smooth profile can in principle reveal λ from its second derivative right at its zero-damage support tip. This note replaces that delicate tip readout by **two support-matched profiles and a global first-derivative integral**. It is a mathematical profile measurement model, not an elasticity test or a demonstrated physical sampling protocol.

On a known interval I=[s,b] consider two AT1 half minimizers with the same positive coefficient a and λ>0. The first, U_R, is pinned at s and decays to zero with zero flux at b; the second, U_L, is pinned at b and decays to zero with zero flux at s. Each is extended by zero in its unpinned direction. Heights may be selected to match the same endpoints; the [explicit one-sided support rule](../at1-total-amplitude-profile-inverse/README.md) is strictly monotone in support length and permits this. They minimize the static functional with density a(λ u'^2+u/λ) on their respective half-lines.

If the two registered profiles are known exactly, then λ and the relative weight a/∫_I a are known exactly, with just one additional absolute endpoint flux returning the weight's scale. Under fixed positive bounds, a uniformly β-Hölder prior (0<β≤1), and sup-norm error ≤δ on the full two profiles with known shared endpoints, optimal worst-case rates are
```
length λ:             δ^(2β/(β+1)),
relative weight a/A:   δ^(β/(β+1)).
```
The weight bound holds in sup and L¹. The lower examples can even have exactly equal known endpoint heights and identical absolute flux between competing models. There is no claim about finding endpoints in noise, approximate support coincidence, or an actual device.

## 1. Exact profile identities and the missing absolute scale

Let A=∫_I a. The interior flux laws from the free tips are
```
U_L'(x)= [∫_s^x a]/[2λ² a(x)],
U_R'(x)=−[∫_x^b a]/[2λ² a(x)].
```
Their difference P=U_L−U_R has derivative D>0 uniformly on I, even at the two endpoints in one-sided derivatives:
```
D = A/(2λ² a),      λ²=(1/2)∫_I 1/D,
a/A = 1/(2λ² D).
```
No division is taken by the slope of a single profile at its zero-flux tip. Multiplication of a by an arbitrary positive constant does not change either profile, so absolute scale truly is lost. Both oriented pin fluxes equal z=A/(2λ) in the earlier convention. If this extra absolute scalar is available, a=z/(λ D). The formulas extend to positive bounded measurable a in the a.e. derivative sense.

## 2. Sharp upper rates in raw profile noise

Use feasible-model comparison. Two admissible pairs matching the same noisy input have differences in P bounded by Cδ. Their derivatives D_i are uniformly positive and uniformly C^β by the stated prior and length bounds. Let u=P_1−P_2. Uniform one-sided/central secants give `∥u'∥∞≤C δ^(β/(β+1))`. Direct substitution in the relative weight formula now gives the asserted upper bound for the weight (with the improved length error below).

For the length expand the integral difference of 1/D at D_2. The quadratic remainder costs O(∥u'∥∞²). The linear term is ∫B u', where B=−D_2^(-2) has a uniform C^β bound. Extend B continuously by reflection past the known endpoints and mollify at scale r. On I one has `∥B−B_r∥∞≤C r^β` and `∥B_r'∥_1≤C r^(β−1)`. For the smoothed term integrate by parts, keeping the two endpoint terms, whose combined magnitude is O(δ). For the remainder use the bound on u'. Balancing r comparable to δ^(1/(β+1)) gives
```
|∫1/D_1−∫1/D_2| ≤ C δ^(2β/(β+1)).
```
The result passes to λ on a positive compact interval. Choose any feasible exact model; the true one supplies existence. This exploits integrated accuracy, not higher regularity of noisy profile readings.

## 3. Matching lower examples with identical tips, heights, and optional flux

For an explicit nondegenerate test class let I=[0,1], D_0 a positive constant, and
```
D_N(x)=D_0[1+ε cos(2π N x)],     ε=c N^(−β)
```
with small fixed c and integer N. Use the identities of §1 in reverse: let `2λ_N²=∫1/D_N`, set the normalized weight proportional to 1/D_N, and let z be any common positive absolute pin flux (choose a_N=z/(λ_N D_N)). With F_N(x)=∫_0^x D_N^(-1)/∫_0^1 D_N^(-1), the exact reconstructed derivatives are
```
U_L,N'=D_N F_N,    U_R,N'=−D_N(1−F_N),
U_L,N(0)=0, U_R,N(1)=0.
```
They satisfy the compact support equations, with the same endpoints as the homogeneous example and within a fixed positive Hölder class. The selected scaling makes the absolute flux exactly the same for both models. Symmetry gives F_N(1−x)=1−F_N(x), while D_N is symmetric and has mean D_0. Thus both pin heights are exactly D_0/2, also the same in both models. All comparisons can therefore use matching known heights, not just approximately matched ones.

The normalized inverse factor in F_N' is microscopic-periodic with mean one, and its difference from 1 is bounded by Cε. Consequently ∥F_N−x∥∞≤C ε/N. In integrating each profile derivative, the induced error from this term is O(ε/N); the other term has oscillatory factor D_N−D_0 with primitive of norm O(ε/N), multiplied by x or (1−x), and gives the same bound by integration by parts. The two **raw exact profile curves** therefore differ from the homogeneous pair by at most C ε/N. Meanwhile
```
λ_N²/λ_0²−1 = mean[(ε cos(2π N x))²/(1+ε cos(2π N x))] ≍ ε².
```
The two normalized weights differ by order ε in sup and L¹ (the denominator normalization differs from 1 only by O(ε²), while the absolute cosine has nonzero mean). Choose N on a sufficiently coarse-constant multiple of δ^(−1/(β+1)); shared midpoint noisy profiles then fit both models. This yields the lower rates, even if the common flux and the endpoints and heights are supplied without noise. Other fixed interval widths can be obtained by rescaling; the lower requires that the admitted class contain this interior homogeneous neighborhood.

## Replay

Run `python3 check.py | cmp - replay.txt`. Exact rational examples check the calibration identity for a piecewise constant derivative profile, identical pin heights under reflection symmetry, and the two Hölder rates' scaling. The raw-noise lower uses the explicit analytic sinusoidal construction above, not a noisy numerical trial.
