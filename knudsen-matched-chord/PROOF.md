# Cosine-law slab capacity and certified gap

## 1. Law and normalization

For valid wall or port points \(z,z'\) with mutual visibility, the diffuse-reflection collision kernel for a specific transverse lift is
\[
 K(z,z')=\frac{(n_z\cdot(z'-z))_+(n_{z'}\cdot(z-z'))_+}
                   {\pi |z-z'|^4}.
\]
If not visible that lift contributes zero. Use the sum of lift contributions on the transverse two-torus. Ignore edge, grazing, and exact sideways direction events of zero emission measure. With the inlet and outlet included as emitting boundary for the single-step kernel, symmetry and row mass one give a reversible surface-measure kernel. The actual process simply absorbs at its ports. For a potential with port values zero and one, set
\[
 {\cal E}(h)=\tfrac12\iint K(z,z')[h(z')-h(z)]^2\,d\sigma(z)\,d\sigma(z').
\]
The committor to the outlet before inlet is \(K\)-harmonic in the interior boundary (the wall). It minimizes this energy by expansion against zero-port variations. For that committor, \({\cal E}(h)=\int h(h-Kh)=\int_{\rm outlet}(1-Kh)=\int_{\rm inlet}Kh\), using symmetry and mass conservation. The last integral is inlet pore area times transmission under uniform inlet launch. This establishes the capacity identity without using a macroscopic transport limit or geometric monotonicity. It also gives the directed probability normalizations when the exit path is allowed to hit unnamed wall pieces arbitrarily often.

**Plane-crossing bound.** Write the oriented flight measure before the next collision as \(d\sigma(z)\,(\omega\cdot n_z)_+d\omega/\pi\). Map a flight that crosses a specified planar aperture to its crossing point and same direction. For fixed direction the projection Jacobian converts \(|\omega\cdot n_z|d\sigma(z)\) into \(|\omega_x|dA\). There is at most one preimage for each pair (crossing point, direction) because following the backwards ray reaches the unique most recent boundary point. Consequently measures of such crossings are bounded by aperture-surface measure times the full incident cosine angular measure. Either flight orientation uses its own hemisphere. This follows in the transverse periodic lift as well; projection on the torus does not create a second last collision. The ports' reflection in this auxiliary identity only means a new flight is launched to obtain the kernel, not that particles entering an actual absorbing port return.

## 2. S lower bound: a chain of actual visible wall patches

In S use the broad row \(y=z=0\). The full radius-\(R\) straight cylinder through the slab is inside the pore up to its exposed wall at the source patches. In each of its \(2N\) necks choose a patch with axial coordinate within \(0.01\) of the neck center and angular coordinate within \(0.1\) radians of alternately the positive and negative \(y\)-direction. Each patch has area \(R/250=1/2000\), even when its centerline lies at the transverse-period seam: use the intrinsic patch on the cylinder. Append port disks of radius \(R/4\) at its endpoints; their areas are larger. Any straight segment between adjacent neck patches (or between a port patch and its neighboring neck patch) is visible by convexity of the open transverse disk between its strict chord endpoints. The open adjoining cubes include that disk. The incidence dot products are each at least \(R\) for opposite neck patches; at a port link they are at least \(3R/4\) radially and \(0.49\) axially. Distances are less than 2 in the chosen lift, so in all cases \(K\ge k_0=R^2/(32\pi)\). These are actual scatterable walls, not artificially inserted reflecting walls of a comparison cylinder.

For any admissible \(h\), keep only consecutive patch-pair terms in the energy. They are disjoint pair sets, and their symmetric copies cancel the outer \(1/2\). By Jensen this keeps at least \(k_0(1/2000)^2\) times the sum of squared differences of patch means. A chain with \(2N+1\le3N\) links and endpoint means zero and one yields, by Cauchy,
\[
 \min{\cal E}_S \ge {k_0\over3N(2000)^2}
      = {1\over24{,}576{,}000{,}000\,\pi N}.
\]

## 3. W upper bound: charge the squared voltage change to narrow collars

There are \(N\) \(x\)-intervals of length \(d=1/2\) centered at \(x=2j+3/2\), \(0\le j<N\), where all available pores are the four parallel narrow collars. The \(y,z\)-directed tubes and chambers cannot meet these intervals since their \(x\)-support is within \(a\) of integers. Define a test \(h\) depending only on \(x\), increasing linearly by \(1/N\) across each such interval and constant elsewhere. For an oriented straight flight let \(b_j\in[0,1]\) be the fraction of that interval traversed and \(m\) the number with \(b_j>0\). The absolute \(h\)-difference is \((\sum_j b_j)/N\).

**Single-collar second moment.** For any specified \(j\), consider oriented flights that meet the \(j\)-th interval. They either launch from one of its four cylindrical sidewalls or enter one of the eight collar portals from elsewhere. The axial distance traveled within the cylinder is bounded by \(2r|\omega_x|/|\omega_\perp|\) as well as \(d\). For sidewall launches, polar angle \(\theta\) measured from \(+x\) gives \((\omega\cdot n)_+\le\sin\theta\). Therefore the angular expectation of \(b_j^2\) is at most
\[
 {4r^2\over\pi d^2}\int_{\mathbb S^2}\frac{\cos^2\theta}{\sin^2\theta}\sin\theta\,d\omega
   ={4\pi r^2\over d^2}.
\]
The combined sidewall area \(8\pi r d\) gives contribution at most \(64\pi^2 r^3\). For portal entrances use the aperture projection bound. Under normalized axial cosine weighting \(t=\sin^2\theta\) is uniform on \([0,1]\). With \(q=(2r/d)^2\), the angular average of \(b_j^2\) is bounded by
\[
  \int_0^1 \min(1,q/t)\,dt=q(1+\log(1/q))\le2\sqrt q=8r .
\]
The eight portal disks contribute at most \(64\pi r^3\). Thus the total oriented second moment per interval is at most \(64(\pi^2+\pi)r^3\). These statements bound truncated flights as well as flights hitting an aperture at either direction; no product rule for successive collision events is assumed.

**Multiple-collar long flights.** If \(m\le3\), then \((\sum b_j)^2\le3\sum b_j^2\). If \(m\ge4\), there are at least \(m-2\) fully traversed intervals; an entire collar of length \(d\) forces transverse slope \(|\omega_\perp/\omega_x|\le2r/d=4r\). Any points in two successive collar intervals then differ by at most \(4r(2+d)=10r\) in the transverse plane. As distinct collar centers in the transverse lift have separation at least one and every such point is within \(r\) of its center, \(12r<1\) forces all touched centers to be the same lifted center. Between first and last touched intervals the axial separation of chosen collar points is at least \(2(m-1)-d\ge m\); therefore the slope falls below \(2r/m\). Each such flight crosses the center plane of each fully traversed interval, and \(m^2\le2m(m-2)\), so charge at most \(2m\) to each such crossing.

At any fixed midpoint aperture, after normalizing the angular factor using the incidence cosine, a flight in this charged class with \(m\ge q\ge4\) has angular fraction at most \(4r^2/q^2\) (integrate the cosine hemisphere restricted to \(|\omega_\perp/\omega_x|\le2r/q\)). The first moment on \(m\ge4\) is at most \(4(4r^2/16)+4r^2\sum_{q\ge5}q^{-2}\le2r^2\). Counting gate area \(4\pi r^2\), the two signs, \(N\) gates and charge \(2m\) bounds this oriented long-flight \((\sum b_j)^2\) integral by \(32\pi Nr^4\). This argument expressly accounts for ballistic jumps over more than one interval.

Divide the sums by \(2N^2\) for the original energy. With a little slack,
\[
  {\cal E}_W(h)\le{192(\pi^2+\pi)r^3+16\pi r^4\over N}
       \le {3000r^3\over N}.
\]
W does transmit: there is an unobstructed straight optically narrow cylinder of radius \(r\) through the slab, so a positive solid angle of sufficiently axial launch rays starting in a smaller disk reaches the outlet without scattering. The argument in W uses an upper trial and that positive probability, not any lower monotonicity with respect to enlarging a reflecting domain.
