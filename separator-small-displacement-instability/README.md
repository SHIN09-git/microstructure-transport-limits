# Arbitrarily small registered displacements need not control through-plane transport

Analytic note, author self-check. Complements the [affine compression envelope](../separator-affine-transport-envelope/README.md). This is a synthetic porous geometry and a conductivity inverse limitation, not a claim about separator manufacturing, microscopy performance, or damage thresholds.

## Result

There are paired exactly half-pore periodic media on the 3D unit torus with scalar pore conductivity σ and insulating solid, related by a smooth volume-preserving diffeomorphism Φ_m isotopic to the identity, with
     
     sup |Φ_m−Id| ≤ m^(−1/2),
     K_z(before) → σ/2,          0<K_z(after) ≤ C σ m^(−1/2).
     
Both phases are connected and each has loops of unit winding along x, y and z, before and after. Thus even exact registration by a map with vanishing maximum displacement, exact porosity and matched phase connectivity do not yield a uniform multiplicative conductivity bound across fine morphology families. The derivatives of these maps are not uniformly close to identity and their smallest channel scale shrinks with m. This does not contradict stability under controlled geometric derivatives or minimum feature radius.

## A volume-balanced bicontinuous starting medium

Let n=m², (δ=1/(4n)), and set ε=1/m for m sufficiently large. In the core y-layer ε<y<1−ε take n periodic x-stripes of pore half-width δ, constant in z and centered with pitch 1/n. The stripe porosity is exactly one half. In the next y-layer 0<y<ε put a full pore sheet; in the opposite layer 1−ε<y<1 put a full solid sheet. Add one cylindrical pore connector through the solid sheet, and remove an equal-volume cylindrical solid connector from the pore sheet, with the same radius smaller than δ and with cross-sectional disks in the (x,z) plane. Center the pore connector strictly inside an x-pore stripe and the solid connector strictly inside an x-solid stripe; choose their disks disjoint. Include the natural open matching parts through interfaces. The two sheets and the two equal connectors preserve porosity exactly at 1/2.

Every pore stripe attaches to the pore sheet, and every solid stripe to the solid sheet, so both phases are connected. A z-loop lies in any core stripe of that phase; an x-loop lies in its respective sheet away from the connector's z-coordinate. A y-loop passes through its connector, its matching core stripe, and the other side of its own phase sheet by periodicity. Since all core pore stripes are open vertically, the straight-column flux trial yields (K_z(before)≥σ(1−2ε)/2); the constant-potential-gradient upper bound is σ/2.

## Vanishing displacement / diverging derivatives

Put (f_m(z)=m^{-1/2}sin(2πmz)) and (Φ_m(x,y,z)=(x+f_m(z),y,z)) on the torus. It preserves volume, is smooth and invertible, and its linear t-interpolation in displacement is an isotopy. Both the maximum displacement and exact winding class statements follow. Each m still has positive through conductivity, by Piola-transporting the admissible finite-energy straight-column flux of the original medium.

Let d_n be a periodic sawtooth centered at each pore stripe, equal to the signed local x coordinate ξ in the pore and continued linearly with slope −1 through the equal-width solid gap. Thus it is continuous, Lipschitz, (|d_n|≤δ), and (d_n'=1) on the core pore stripes. In the sheared medium use the quasiperiodic test potential
     
     U=z+A(z)d_n(x−f_m(z)),          A(z)=f'_m(z)/(1+f'_m(z)^2).
     
On each sheared core pore stripe, ∂_xU=A and ∂_zU=1−A f'_m+A'ξ. The ξ cross term integrates exactly to zero by local symmetry. Dividing the resulting bound by σ, the core contribution is at most
     
     (1/2)∫₀¹[1/(1+f_m'^2)+(δ²/3)|A'|²] dz .
     
The first integral is (1/sqrt{1+4π²m}). The derivative bound (|A'|≤|f_m''|) gives a crude O(1/m) remainder. Retaining |A'|≤|f_m''|/(1+f_m'^2) makes the core factor at most [1+π^4/(3m)]/sqrt(1+4π²m). On the pore sheet and connector pieces, the trial gradient is bounded independently of m: |A|≤1/2, |Af'|≤1, and δ |A'|≤C/√m, while |d_n'|≤1 globally. Those pieces have total volume O(1/m). The energy upper bound follows. This construction does not require loss of a path, creation of a bottleneck by topology change, or a change of the fluid properties.

If solid conductivity is small but positive instead of zero, the same test adds at most C times that conductivity to the upper bound (the trial gradient is bounded globally). An absolute collapse to zero in this variant requires the insulating contrast to grow along the sequence. The conclusion is about conformance and a transport observable, not about real image-derived sup-norm errors being adversarial.

Run `python3 check.py | cmp - replay.txt` to verify sizes, conservation, the stripe-average identity and the displayed rate bounds. This is an explicit admissible-field construction, not a PDE discretization.
