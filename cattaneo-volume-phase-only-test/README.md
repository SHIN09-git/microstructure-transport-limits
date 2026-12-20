# Three phase-only readings detect Cattaneo memory in a matched volume eigenmode

Author-checked research note; not peer reviewed. This is an exact model result assuming calibrated phase and a common **nonnegative real contact addend**. It is not an analysis of any published thermoreflectance phase trace.

Let s=iω, t=ω², and for a nonzero Stieltjes response F(s)=R₀+∫(s+r)^{-1}dμ(r) with R₀≥0 and μ≠0, define the phase feature

    H(t) = ω Re F(iω) / [−Im F(iω)].

It is a complete Bernstein function of t, hence nondecreasing and concave. An atom at zero alone with no constant gives H=0. A purely real constant has zero imaginary part and is treated separately. One calibrated positive imaginary phase violates Stieltjes positivity directly.

### Concavity from the positive spectrum

Write U(t)=∫(r²+t)^{-1}dμ(r) and V(t)=R₀+∫r(r²+t)^{-1}dμ(r); then H=V/U. Both integrals continue on the slit plane with absolute convergence locally, and U is zero-free. For t in the upper half-plane, the imaginary part of V over U equals Im(V overline U)/|U|². The constant term is nonnegative. Symmetrizing the double integral gives a nonnegative integrand proportional to

    Im(t) (r−u)(r²−u²) / ( |r²+t|² |u²+t|² ).

Therefore H maps the upper half-plane into itself and is nonnegative on the positive axis, so the [complete Bernstein characterization](https://doi.org/10.1515/9783110269338) gives the claim.

### Cattaneo eigenmode and real contact

For a matched [volume eigenmode](../cattaneo-volumetric-two-frequency-witness/README.md) use dimensionless p=iω, a>0, and observed F=R+G(1+p)/(p²+p+a) with R≥0, G>0. If t+1−a<0 the imaginary part is positive, already detecting failure. On the lagging regime t+1−a>0, set z=R/G. Directly,

    H(t) = z(t−a) + a(1+z)/(t+1−a).

Thus its curvature is strictly positive throughout that regime. Any three distinct lagging frequencies reject all positive Stieltjes spectra: the ordered secant slopes increase instead of decreasing, independent of the unknown shared R and G. When R=0, H itself strictly decreases, so two lagging phase-only readings suffice. Unknown phase rotation does not cancel in this feature. Ties at a phase zero are outside the displayed ratio, and the high-frequency curvature becomes small, so this is not a universal noisy guarantee.

This is not the same as testing the [surface flux port](../cattaneo-three-phase-certificate/README.md), which can have a different threshold under the same material law, nor does it recover τ without further modeling.

Replay: python3 check.py | cmp - replay.txt.
