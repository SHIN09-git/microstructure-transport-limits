# Low-height total AT1 scans calibrate the unknown length

Research note, author checked, not peer reviewed. We consider the same [one-dimensional registered damage-only AT1 action](../at1-total-amplitude-profile-inverse/README.md)
```
J(s,H)=inf_(u≥0, u(s)=H) ∫ a(x)[λ u'(x)²+u(x)/λ] dx,
```
with unknown constant λ>0 and a positive C² periodic coefficient a. This is the stated unnormalized action and no full fracture-propagation or experimental interpretation is attached. The previous known-λ uniqueness uses height derivative profiles at an arbitrary positive height; the method here instead uses raw exact scans at heights tending to zero.

Uniformly in s as H↓0,
```
J(s,H)/H^(3/2) = (8/3)a(s) +
   λ² H [ (8/15) a''(s) − (16/45) a'(s)²/a(s) ] + o(H).
```
Thus exact scans at any sequence of positive heights converging to zero identify a by the leading term. For nonconstant a they also identify λ; the next coefficient of the **spatial mean** already suffices once a is known. For constant a, J=(8/3)aH^(3/2) exactly for all λ, so calibration is impossible even with all heights.

## 1. Height and length scaling, including the moving tips

The substitution u=H v turns the length in the unit-height problem into μ=λ√H and gives the overall factor H^(3/2). Scale the normal coordinate by x=s+μ y. The unit-height energy is then ∫ a(s+μ y)(v'^2+v) dy with v(0)=1 and compact support. At μ=0, the normal profile is
```
v_0(y)=(1−|y|/2)_+²,
```
with support [−2,2]. For the right profile use the [exact support formula](../at1-total-amplitude-profile-inverse/README.md) in the rescaled coordinate with λ=1. Its tip R_{s,μ} is determined by
```
1=(1/2)∫_0^R [1/a(s+μ y)] ∫_y^R a(s+μ z) dz dy.
```
At μ=0 the right side is R²/4 and its R derivative at 2 is 1, so the implicit function theorem and uniform C² regularity give two derivatives in signed μ, uniformly in s near zero, and R=2+O(μ). Use the same formula from y to R to extend the profile smoothly as a formula to a fixed y-neighborhood of 2 (the extension beyond the tip is not the actual minimizer). The left profile is the reflected right profile with signed μ negated. The endpoint identities are v=v'=0 at each moving tip; both the local energy density and its first derivatives along the moving endpoint make no boundary contribution through the second-order expansion. More explicitly, `L(μ,R(μ))=0` identically, and at μ=0 the partial derivative of L=a(v'^2+v) at y=2 also vanishes because v'=0 and the first μ-variation of v at the tip is zero. Thus differentiating the integral to second order reduces to the fixed base half interval plus zero boundary terms. Uniform Taylor remainder follows by the C² assumptions and compactness of s.

## 2. First variation of the profile and the curvature coefficient

On 0≤y≤2 write `v=v_0+μ w+O(μ²)` in the extended formula. Differentiating 2(a v')'=a at μ=0 and v(0)=1, v(R)=0 gives
```
w''=−(a'(s)/a(s)) v_0',   w(0)=w(2)=0,
w(y)= (a'(s)/a(s)) [y²/2−y³/12−2y/3].
```
The left correction is its odd extension. Thus the order μ contribution to the full energy cancels by parity. The direct weight contribution at order μ² is
```
(a''/2)∫_(-2)^2 y²(v_0'^2+v_0)dy = (8/15) a''.
```
The minimizing correction subtracts `a∫ w'^2 dy`, equal to `(16/45)(a')²/a`. Indeed, testing the linearized stationary equation against w changes the weight-profile cross term into −2a∫w'^2; the profile's own quadratic term adds back a∫w'^2. The second-order correction of v appears only in the base first variation, zero on admissible variations at the pin, with zero derivative at the tip. Both integrals are exact elementary polynomial integrals on the fixed support. At order zero the two halves carry 8a/3. Substitute μ²=λ² H to obtain the formula.

## 3. Calibration and a limitation of this readout

Integrating the next coefficient in s cancels mean(a'') by periodicity. For positive nonconstant C² a,
```
lim_(H↓0) [mean_s(J(s,H)/H^(3/2))−(8/3)mean(a)]/H
 = −(16/45) λ² ∫_0^1 (a')²/a.
```
The integral on the right is positive and known after the leading reconstruction. Therefore this one scalar low-height correction calibrates λ. The raw action signal carrying the next coefficient is of order H^(5/2), so fixed raw absolute noise need not make this estimator useful at very small heights. No claim of stable derivative extraction, optimal noise rates, or experimental feasibility is made here.

## Replay

Run `python3 check.py | cmp - replay.txt`. Polynomial derivatives and moments are checked with exact fractions, including the two constants 8/15 and 16/45. The C² expansion and support argument are analytic.
