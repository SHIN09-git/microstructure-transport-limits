# Bounded position ambiguity survives full winding and exact sectional volumes

Research draft; not peer reviewed. On the three-dimensional unit torus at fixed scalar contrast two, there is a fixed positive reach floor \(\rho_*>0\) and, for all sufficiently small position budgets s, a pair of two-phase smooth materials such that:
- each phase of each specimen is connected and winds in all three coordinate directions;
- both have exactly one-half high volume and the entire axial **area fraction profile** is identical in every direction;
- a smooth specimen-dependent position warp of sup displacement at most s makes the exact phase-label transcript identical for all nominal coordinates and all adaptive protocols;
- their true x conductivity differs by at least \(c s\), with c fixed on this particular family.

This extends the companion unconnected slab counterexample. It does not match true minimum cuts, higher-order statistics or area measured on arbitrarily oriented sections. The allowed reach can be small and there is no empirical calibration or arbitrary manufacturing guarantee. The hidden position warp need not be accepted in a different experiment with externally known accurate coordinates.

## 1. Nonconstant conductivity with a common untouched strip

Choose a smooth real nonconstant 1-periodic profile \(P\) with compact support in an open proper x interval; take a small range of shifts \(\theta\) so a fixed open x strip has both \(P(x)=P(x+\theta)=0\) for its closure. Use flat high z slabs with endpoints \(0,1/4\) and \(1/2,3/4\), and translate the two whole slabs at x by \(a P(x)\) and \(a P(x+\theta)\), respectively, for fixed sufficiently small a>0. Individual thicknesses, volume, and all x-section fractions are exact. For any fixed z their x-averaged fraction is independent of \(\theta\): the translations have the same distribution under uniform x for every phase shift, and the two slab indicators add since their moving intervals are disjoint. The third axis is passive. All materials in the family are exactly flat in the designated untouched strip.

The explicit vertical transport of the companion theorem, with periodic shifts \(S=a\chi_1(z)P(x)+a\chi_2(z)P(x+\theta)\), is the identity in that strip. Its pulled-back affine x-energy is exactly arithmetic mean and its divergence source exactly \(-\sigma_0' S_x\). Under the flat inverse each nonzero horizontal Fourier mode n has frequency \(k=2\pi |n|\) and separates in z. The cross energy between the two opposite interface pairs is
\[
 C_{12}(k)=
 [D+b_H+b_L]^{-1}-[D+b_H-b_L]^{-1}<0,
\]
with \(D=k(1+\eta)\coth(k/4), b_H=k\operatorname{csch}(k/4), b_L=\eta k\operatorname{csch}(k/4)\), \(\eta=1/2\). This is obtained by the even/odd half-period matrix diagonalization shown in the companion proof. The \(\theta\)-dependent part of the coefficient of the a² energy loss is a fixed positive factor times
\[
 \sum_{n\ge1} (2\pi n)^2 |\widehat P(n)|^2 C_{12}(2\pi n)
                                      \cos(2\pi n\theta).
\]
There is at least one nonzero coefficient and each nonzero coefficient is negative. Moreover \(C_{12}(k)=O(k^{-1}e^{-k/4})\), so this series is real analytic in \(\theta\) even though P need not be analytic. It is nonconstant on the allowed open shift interval; choose two interior values with different second-order coefficients. The uniform \(O(a^3)\) remainder for the actual effective energy follows by comparing pulled-back and flat inverses in the flat-energy Hilbert space, as the coefficient perturbation is \(O(a)\) and the exact source \(O(a)\). Choose a small but fixed a making the true x-conductivities at these two shifts distinct.

## 2. Common smooth links ensure both phases wind and preserve the matched profiles

Inside the untouched strip choose two disjoint well separated centers in the transverse (x,y) torus, with equal x coordinate and different y coordinates. In a radius-O(r) cylinder over the first center add a straight high core reaching all z; at the second center remove the congruent translated low core. Work in the flat untouched strip, with fixed r sufficiently small. The modified construction is independent of \(\theta\) within those disks and elsewhere the old slabs are unchanged.

More explicitly, for the high addition use the union of each high slab with the cylinder of radius r; smooth each of the four joins in disjoint collars of radial and vertical thickness \(O(r)\), by rounding outward. In the radial–z half-plane the two perpendicular boundary rays can be joined by a smooth monotone arc that has horizontal and vertical tangencies and all higher jets equal to those of the rays at each endpoint (integrate a smooth monotone angle interpolant constant near its two endpoints, choosing a compact interpolation length of order r). Revolve around the cylinder axis in a ring of positive radius, leaving outer flat faces and the inner vertical core exactly as required. The added phase still contains the full radius-r straight core and each original high region away from the other edit. At the second cylinder use exactly the geometric complement of the first rule, translated by the center shift and z+1/4. In this flat strip the base high/low allocation is swapped by z+1/4, so the removed high volume is exactly the added high volume. The two edits are disjoint. This proves smoothness, exact half volume, and supports of differences confined to fixed disks. Because the edits are **common** they leave equality of every axial section profile intact. They do not have to leave that profile equal to the old numeric value.

Each original slab outside the disks is connected after the local deletion: in flat coordinates its transverse slice is a punctured torus with only a small disk removed, and all points outside the hole connect through any fixed unaffected vertical line across the slab. In the rounded transition a radius cut is an interval at every height and any retained portion connects radially to the original slab exterior of the edit; the added collars attach to their straight core. Transport by the common-patch identity map takes this argument to every member. Thus the two high slabs are joined by the high core, and both low slabs by the low core. An untouched transverse loop each in x and y survives in a slab of either phase (choose a different y or x from the disk centers), and a vertical loop is provided by each core. The graph maps are isotopic to identity as ambient maps and preserve the winding. The fixed reference interface after rounding is compact smooth embedded and has a positive reach; the smooth bounded family of phase transports, parameter in a compact subinterval, has a common smaller positive reach by local curvature bounds and nonlocal compact separation.

## 3. Response persists, and position ambiguity is exact

For each of the two chosen shifts the core edits change volume \(O(r^2)\). At fixed contrast and fixed old smooth geometry the true tensors converge to their old values as \(r\downarrow0\). To see both inequalities at a unit direction, use the old affine cell potential as a primal test after editing, and use the old divergence-free current \(j=\sigma_{\rm old}\nabla U\) in the dual formula
\[
 e^\top K e=\sup_{\operatorname{div} j=0}
                \left(2e\cdot\langle j\rangle-\int \sigma^{-1}|j|^2\right).
\]
Both old fields are bounded by the transmission estimate at fixed contrast. The edit-dependent energies of these tests change by \(O(r^2)\). Choose a small fixed r preserving the distinct true x-conductivities. The core geometry now stays fixed in the untouched strip. Outside it the same \(\theta\)-dependent smooth diffeomorphism transports the full modified materials, so the effective conductivity is continuously differentiable in \(\theta\) by pulling back to a fixed two-phase Hilbert space and differentiating the uniformly positive inverse. By the distinct values it has a nonzero derivative at some interior \(\theta_*\). Compare \(\theta_*\) with \(\theta_*+c_0 s\) for small s. The true x-response differs by at least \(c s\). The two materials are related by \(T_{\theta_*+c_0s} T_{\theta_*}^{-1}\), whose sup displacement is ≤s for small fixed \(c_0\) by the known profile derivative. It is the identity at the common edits. Label one specimen at each nominal site and the other at the mapped site, both with exact phase labels and permissible positional error. Their transcripts and all stated side information are exactly identical; any narrower relative conductivity claim must fail on one specimen with probability at least one-half.

The positive reach asserted is for this fixed construction, not a uniform radius while shrinking r, nor a claim of quantitative choice large enough for any specified manufacturing process.

Run python3 winding-check.py | cmp - winding-replay.txt for the cross-coupling and exact half-volume checks.
