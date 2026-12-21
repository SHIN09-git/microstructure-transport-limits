# A missing vertical Fourier axis can hide conductivity

Author-side research check. Two registered separated periodic binary stacks match exact phase volume and every phase Fourier coefficient off the nonzero vertical axis (including DC); their tangential conductivity nevertheless differs at fixed contrast 2. The [flat no-slip counterexample](../ct-conical-visibility-graph-stacks/README.md) does not give this: purely flat horizontal scalar laminates with a common fraction have equal tensors. The new construction makes a *common* wavy wall probe the different arrangement of distant flat layers. No experimental or finite specimen CT claim.

On the unit torus, profiles across eight z bins of width 1/8 are A=(2,2,2,1,1,2,1,1), B=(2,2,1,1,2,2,1,1). Move only their shared upward interface at z=0 to t cos(2pi x), using the same lift and an anchor inside the last bin away from zero. For |t|<1/16 both have two separated high intervals, and high volume still 1/2 (mean displacement zero). Because their deformed near-wall strips coincide, the binary difference is still exactly the original z-only difference in zero-based bins 2 and 4. Thus every coefficient at nonzero horizontal wave vector remains identical after arbitrary shared scalar Fourier blur.

## Directional energy and a finite witness

Write k=2pi, h(x)=t cos(kx), and apply the x load. The standard corrector identity is K_xx=mean(a)−integral a |grad phi|². At t=0 the corrector vanishes. Integrating the weak equation of phi_t/t by parts in x gives, up to a fixed common sign, the forcing k sin(kx) times trace at z=h(x) (the conductivity jump is one). Moving this trace back to zero changes the functional by at most k sqrt(|t|) ||grad test||₂ by vertical Cauchy–Schwarz on the swept strip. The flat normalized solution is phi_1=(k/T) sin(kx) v(z), with
```
T=min { integral a_0(z)(v'^2+k²v²) dz : v periodic, v(0)=1 } .
```
The one-variable conormal jump at the fixed-value point is T, hence this is indeed the normalized solution. Coercivity shows phi_t/t→phi_1 strongly in H¹: the extra weak residual from changed coefficient has norm at most sqrt(2|t|) ||grad phi_1||∞. Therefore K_xx(t)=3/2−t²[k²/(2T)+O(sqrt(|t|))].

For q=exp(k/8), let C=(q+q^-1)/2 and S=(q−q^-1)/2. In a bin of conductivity a the state (v,a v'/k) is propagated by the matrix of rows (C,S/a),(a S,C). The total product M uses the last slab on the left; det M=1 and solving v(0)=v(1)=1 gives T/k=(tr M−2)/M_01, with M_01>0. Direct expansion yields
```
(tr M_A−2)(M_B)_01−(tr M_B−2)(M_A)_01
= 27(q−1)^5(q+1)^5(q²+1)^3(9q^8+4q^6+14q^4+4q²+9)/(1024 q^12)>0 .
```
Hence A is strictly more conductive along x for sufficiently small t≠0. Both y responses remain arithmetic since the coefficients are y-invariant. The checker clears q^16 (both sides have degree at most 32), verifies the polynomial identity at 33 rational nodes, then encloses pi and exp(pi/4) by rational Taylor bounds to check that the deficit coefficient in B exceeds A by >1/100.

For an explicit t, a_0≥1 gives T≥2k tanh(k/2)>k. Also 0≤v≤1 by truncation, and hyperbolic interpolation in each original bin gives |v'|≤k(coth(k/8)+csch(k/8))=k coth(k/16)<3k. Therefore ||grad phi_1||∞≤4k<28. The residual estimates above and coercivity give ||grad(phi_t/t−phi_1)||₂≤50 sqrt(|t|). When |t|≤1/2500 the corresponding normalized corrector norm is ≤29. Comparing the two energies bounds the coefficient discrepancy by 2·50·57 sqrt(|t|)+1568 |t| <8000 sqrt(|t|) in each profile (the changed volume is ≤2|t| and the jump is one). In particular at t=10^-14 the strict conductivity difference K_xx,A−K_xx,B exceeds 0.008 t². This is a conservative finite mathematical witness, not device precision or an order-one separation claim.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. All replay arithmetic is rational.
