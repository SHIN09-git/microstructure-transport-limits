# Finite-width crossover of a nearly parallel planar pin in a laminate

Research note, author checked, not peer reviewed. In the previous [periodic tangential model](../angular-law-planar-at2-pin/README.md), the exactly parallel pin and the oblique limit sample material offsets differently. Here finite tangential width resolves the apparent discontinuity. This is the static, damage-only AT2 energy of a prescribed line on a strip with free lateral damage values, not a prediction of elastic crack propagation, tool performance, or toughness experiments.

Fix λ>0 and a positive bounded period-one laminate weight a. Let y∈R be the normal and t∈[0,L] the tangential coordinate, with coefficient a(s+c y+q t), where c=sqrt(1−q²), q∈[0,1), and s is the registered offset of the left pin endpoint. The normalized strip energy is
```
F_(q,L)(s)= (1/(2L)) inf_u ∫ a(s+c y+q t)
   [λ(u_y²+u_t²)+λ^(−1)u²] dy dt,
u(0,t)=1.
```
Admissible functions are H¹ on the strip with just this pin trace; in particular no artificial periodic or Dirichlet constraint is placed on the lateral faces t=0,L. Let E_λ be the full normal [one-dimensional scan](../single-length-pinned-crack-inverse/README.md). Uniformly over L>0, over s, and for 0≤q≤1/2,
```
|F_(q,L)(s) − A_(qL) E_λ(s)| ≤ C q²,
A_b E(s)= (1/b)∫_0^b E(s+r)dr   (b>0),   A_0 E=E.
```
In particular, if q_n→0 and q_n L_n→b finite, the energies converge uniformly in s to A_b E_λ. If q_n L_n→∞ they instead converge to mean E_λ. At fixed L the nearly parallel limit is the offset-dependent exact parallel energy. If one may choose s, take the minimum of the corresponding limiting function. This makes precise what order of limits causes the previous infinite-period jump.

## 1. Lower bound, and an admissible strip trial with small tangential cost

Ignore u_t² and slice at each fixed t. The change of variable z=c y maps the normal problem exactly to the length λc one-dimensional problem at offset σ=s+q t: the derivative and mass coefficients become λc and (λc)^(−1). Hence
```
F_(q,L)(s) ≥ (1/L)∫_0^L E_(λc)(s+q t) dt.
```
For the upper bound use, on the right half y≥0,
```
u(y,t)=U_R^(λc)(σ+c y)/U_R^(λc)(σ)
```
and the left-growing solution U_L on y≤0. At each t this attains the sliced infimum. Floquet log-slopes are uniformly bounded above and below in magnitude since λc lies in a fixed positive interval and a is bounded above and below. Consequently the trial decays exponentially in |y|, uniformly in t and σ. Differentiating the ratio in σ gives a uniformly bounded multiple of the same envelope, valid for weak derivatives even for bounded measurable a; therefore `|u_t|≤C q exp(−γ|y|)`. The normal derivatives are also square integrable, the two halves have matching unit trace, and there are no prescribed data on the lateral faces. After the division by L, the extra tangential cost is at most Cq² regardless of width.

Finally, direct energy comparison gives c E_λ≤E_(λc)≤c^(-1)E_λ since both squared terms scale by factors between c and c^(-1), and E_λ≤M by comparison with the homogeneous exponential. As 1−c≤q², the mean error in replacing E_(λc) by E_λ is O(q²). The stated joint limits follow from continuity and periodicity of E_λ; for b large the incomplete end period contributes at most O(1/b). At q=0 the statement is exact.

## 2. Offset-blind widths and a useful caution

For b>0, A_b E_λ is constant if and only if b is a period of E_λ: differentiate the moving average in s to get (E_λ(s+b)−E_λ(s))/b. By translation equivariance and known-length exact uniqueness, this is equivalent to b being a period of a (almost everywhere). Nonconstant a can have a smaller fundamental period than one. Thus offset information can disappear altogether at commensurate footprint widths even when a itself is strongly nonconstant. At all other b the minimum over registration is strictly less than the mean.

In particular minimum energy versus b need not increase monotonically: at each integer b the limit is the mean, whereas at any nearby b that is not a period the minimum is strictly smaller. For a nonconstant continuous scan, the group of exact periods cannot contain a neighborhood of any integer, since that would force the scan to be constant. These are assertions about the **limiting moving average**. At positive q the measured strip energy has an O(q²) model correction and we do not assert exact offset blindness except when genuine symmetries of the finite problem apply. The lateral end conditions matter and are not silently replaced by a full-period ansatz.

## Replay

Run `python3 check.py | cmp - replay.txt`. It tests the exact rescaling bounds and moving-average blind/nonblind witnesses on a rational piecewise-constant grid profile. The continuum statements come from the written comparison and are not a numerical fit to finite-width fracture specimens.
