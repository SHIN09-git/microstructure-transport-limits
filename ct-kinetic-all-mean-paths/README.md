# Identical log-power spectra but over 2.2× kinetic transmission at every mean free path

Author-side research stage. For the exact [500³, 67%-solid spectral twins](../ct-log-spectrum-diffusion-holdout/README.md), the [reversible finite-specimen diffuse-wall model with isotropic Poisson scattering](../ct-log-spectrum-kinetic-transmission/README.md) has G_A/G_B>2.2 for **every** positive bulk mean free path and in the collisionless case, in sample-thickness units. The prior ballistic proof only separated the pair at large mean free path; the new certificate also works as lambda→0 and throughout the middle range. It treats linear independent isotropic random flights, not a Boltzmann collision operator with general molecular coupling, real catalyst ionomer/adsorption, or a reproduced DSMC experiment. It supplies an out-of-generator obstruction to a spectrum-only prediction including this transition model, not a claim that [Arai et al.](https://doi.org/10.1016/j.jpowsour.2026.239916) reported wrong results in their test set.

## Lower bound via a collapsed infinite-prism flux

A contains a straight rectangular pore prism of cross-section P=[0,W]×[0,b], W=148/500, b=330/500, and sample thickness one. Artificially extend P×R in both depth directions. On this extended prism use only volume–volume event edges with symmetric joint kernel
```
J(X,Y)=exp(−|X−Y|/lambda)/(pi lambda² |X−Y|²).
```
This is exactly the physical interior isotropic-event kernel (both ends within the specimen) for a segment in the prism, using the reversible volume intensity 4/lambda. Collapse the parts z<0 and z>1 onto the two electrodes, discarding links entirely within either same exterior half. Every resulting energy term is dominated by available physical edges. For an interior event X connected to an exterior half, parametrize the destination beyond the electrode by length along the ray: the r² Jacobian cancels r⁻², and integrating from crossing length r0 yields the physical volume–electrode term proportional to exp(−r0/lambda), with only a subset retained due the prism cross-section. For an exterior-to-exterior edge (lower to upper), parameterize by entry point and upward direction omega on the inlet, with outside lengths s1,s2. The first volume Jacobian is omega_z ds1 darea, the second is r² ds2 dOmega, and r=s1+1/omega_z+s2. Integrating e^(−s1/lambda−s2/lambda)/lambda² over the two nonnegative outside lengths leaves exactly the physical direct-flight cosine factor and survival exp(−1/(lambda omega_z)), again with only a subset retained. Thus the collapsed artificial model does not add fictitious energy for a physical trial potential fixed at the electrodes.

Orient links to increasing z and set F(X,Y)=(z_Y−z_X)J(X,Y) in the extended prism (or antisymmetric on both orientations). Integration in z_Y for fixed X is odd, so the extended flux has zero divergence. Its net cut flux at any horizontal plane is E_2, where
```
E_j = integral_{x,y in P} integral_{s>0} s^j exp(−sqrt(|x−y|²+s²)/lambda)
      / [pi lambda² (|x−y|²+s²)] ds dx dy .
```
At each axial separation s the measure of depth coordinates of pairs crossing a plane is s, giving E_2. If a potential is constant 0/1 on the two exterior halves, integration of this flux against its potential drop still equals E_2, by zero divergence and subtraction of a step potential. In the dual energy F²/J the oriented depth pairs not entirely in either same exterior half have measure 1+s at fixed separation s, yielding exactly E_2+E_3. Cauchy–Schwarz against the (dominated) physical trial energy therefore gives
```
G_A >= E_2²/(E_2+E_3).
```
This lower bound allows many bulk collisions; no atom is required to fly across the whole specimen before scattering.

## Explicit bounds for small and intermediate mean free paths

Put A_area=Wb. The transverse overlap of P and its offset r=(r_x,r_y) is at least A_area−b|r_x|−W|r_y| (when either coordinate exceeds its width the right side is nonpositive). Over all of space, isotropic directions and exponential lengths give E_zplus[R² v_z²]=lambda²/3, E_zplus[R³ v_z³]=3lambda³/4 and E_zplus[R³ v_z²|v_x|]=3lambda³/8, where E_zplus includes the indicator v_z>0, not conditional normalization. Multiply by event intensity 4/lambda. Therefore
```
E_2 >= (4/3) A_area lambda − (3/2)(b+W) lambda²,
E_3 <= 3 A_area lambda².
```
These inequalities are useful in the small-lambda regime. For intermediate lambda the checker encloses E_2 from below by a fixed rectangular quadrature with all-box lower signs, integrating 0<s<S=1.5 and offsets x∈[0,W], y∈[0,b], multiplying by four for the transverse signs. A box uses its upper radius (rounded upward by the exact integer square root), lower s, lower transverse overlaps, and worst lambda endpoints separately for the prefactor and exponential. For E_3, use E_3≤S E_2+T; since s³/(r²+s²)≤s and the integrated pair transverse measure is A_area², the omitted tail satisfies
```
T <= A_area²/pi (1+S/lambda) exp(−S/lambda).
```
This increases with lambda at fixed S. The lower function E_2²/[(1+S)E_2+T] increases with E_2. These are rigorous computational enclosures, not nominal integrals.

## B upper at every mean free path, and complete interval cover

Use the narrow-sleeve potential of the [previous kinetic proof](../ct-log-spectrum-kinetic-transmission/README.md), with length ell=72/500, slit width w=2/500 and a=w/ell. For each starting event type, take the minimum of the earlier angle/width bound and the following collision-length bound. The first collision chops the available length at an exponential random length of second moment 2 lambda²; the potential slope is at most 1/ell. For x- and y-normal reflecting walls the z-component squared mean is 1/4, for the z-normal inlet it is 1/2, and for an isotropic interior event it is 1/3. Thus the additional respective upper bounds on the expected squared potential jump are lambda²/(2ell²), lambda²/(2ell²), lambda²/ell², and 2 lambda²/(3ell²). Use the same areas and the interior intensity 4/lambda as before. This upper estimate is O(lambda) when lambda is small, allowing comparison to the bulk-chain lower bound.

The rational replay proves the ratio on (0,.001] by factoring out lambda, then covers [.001,.1] with analytic bounds on rational subintervals, [.1,.65] with the explicit quadrature and tail, and [.65,infinity] by the prior ballistic lower plus geometric B upper at the left endpoint. All interval lower bounds exceed 2.2, and larger values previously obtained individually at high lambda still hold. No untested interpolation of calculated ratios is used.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The replay uses exact integer/rational arithmetic, box geometry grouped by integer radius, floor/ceiling repeated squaring for exponential bounds, and Machin bounds for pi. It is a finite proof checker for the comparison, not a full Boltzmann simulation.
