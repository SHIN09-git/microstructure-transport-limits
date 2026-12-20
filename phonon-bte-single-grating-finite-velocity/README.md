# One nonzero full grating trace determines a finite-velocity Boltzmann spectrum

Research draft, author self-checked; no independent review or experiment. This strengthens the [finite-velocity theorem](../phonon-bte-finite-velocity-identifiability/README.md): full pseudotemperature need be measured at only **one nonzero signed Fourier wavenumber**, not an open band of wavevectors, when projected velocity takes finitely many (unknown) values. The data are the normalized complex response on a positive open Laplace interval for that q, as obtainable in principle from a calibrated full time trace, not one decay constant or its magnitude. We use the ideal infinite-medium, linear energy-conserving relaxation-time model with modewise capacity-proportional input in [Minnich, Phys. Rev. B 91, 085206](https://doi.org/10.1103/PhysRevB.91.085206), Eq. (4). No full collision operator, finite noisy trace, or stability is treated. The [continuous all-vector counterexample](../phonon-bte-all-direction-continuum-gauge/README.md) shows why dropping the finite-velocity prior is unsafe.

**Theorem.** At fixed real q≠0, the joint probability law ν of projected velocity v and rate a, weighted by C a, is determined by H(s,q) if the projected velocity marginal has a finite support of size at least two and a is contained in a compact positive interval. Rates need not be discrete. The finite velocity values, their masses, and the conditional rate laws are not assumed known. No parity assumption is needed for complex H. If there is only one projected velocity, its value is determined but rates are completely invisible. For q=0, H=1/s for every spectrum.

## Proof

Set A(z)=∫(z+a+iqv)^(-1)dν, B(z)=∫v(z+a+iqv)^(-1)dν. The response on z=s>0 satisfies H=A/(zA+iqB), so agreement of H for two laws implies A₁B₂=B₁A₂ wherever the response is initially measured. This identity continues to the complement of a finite collection of disjoint compact horizontal line segments (the rate intervals at each velocity in the **union** of the two supports), since that complement is connected and the transforms are analytic. On s>0 all expressions for H agree with the forward formula without ambiguous divisions; A there has strictly positive real part.

Outside these segments A₁ and B₁ cannot simultaneously vanish. Indeed for z=x+iy,
     
     Im [y A₁(z)+q B₁(z)] = −∫ (y+qv)² / |z+a+iqv|² dν₁ <0,

since two distinct velocities carry mass. Thus one may define the holomorphic common multiplier R locally as A₂/A₁ where A₁≠0, or B₂/B₁ where B₁≠0; they agree on overlaps.

Now fix a segment at velocity v_j from the union, and put D_i=B_i−v_j A_i. Each D_i extends holomorphically across a neighborhood of that whole segment: its v_j terms vanish identically and all other segments are a positive distance away. Moreover at y=−qv_j,
     
     Im D₁(z) = −q ∫_(v≠v_j) (v−v_j)² / |z+a+iqv|² dν₁

is nonzero, including at all points on this segment, even if v_j occurs only in the other law. Thus R extends there as D₂/D₁. Doing this for all segments makes R entire. For large |z|, A_i=1/z+O(1/z²) by normalized mass and bounded support, so R→1. Liouville gives R=1, in particular A₁=A₂. Each line component of the Cauchy transform is unique: take a contour enclosing its segment but no others, integrate A(z) against powers (z+iqv_j)^n, and get the corresponding signed moments of (−a)^n on that line by Cauchy's formula and Fubini. They determine each compact fiber measure; an absent fiber has mass zero. If one candidate had only one velocity, the argument may still take the at-least-two candidate as ν₁ and would force equality, so the two model classes cannot have the same data. If both projected velocities are single-valued, direct cancellation gives H=1/(z+iqv) and confirms the rate gauge.

Run python3 check.py | cmp - replay.txt for an exact segment sign check with rational inputs including points inside the cut's real coordinate range. The analytic continuation and Liouville argument give uniqueness, not a promise of numerical inversion stability.