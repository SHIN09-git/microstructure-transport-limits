# Largest pore diameter can decouple at equal volume and surface area

**Author-self-checked continuum research note; not independently reviewed or an experiment.** There are pairs of connected periodic scaffolds with identical solid fraction and interfacial area, positive stiffness and permeability, and three-axis winding in both phases. Their full effective linear-elasticity tensors and full no-slip Stokes permeability tensors tend to the same positive tensors within each pair, while their largest inscribed pore diameters stay in a fixed ratio of at least \(22/13\). This is a geometric maximum-ball descriptor, not necessarily the specific strut-based \(PS_B\) of a given experiment. The mechanism uses a nearly isolated room containing the volume and surface adjustments; the leakage opening and mechanical stem are allowed to shrink. It does not establish a uniform positive manufacturing scale.

In [Yarali et al., Nature Communications 17, 9359 (2026), pp. 7–8](https://doi.org/10.1038/s41467-026-77121-y), pore size and surface-to-volume ratio were difficult to isolate in the searched strut designs. This is an exact-volume, exact-wall-area, different-geometry mathematical complement, not a discrepancy with their measured sample or a claim about biology. The source journal was CAS 2025 major/minor Zone 1; that applies to the journal, not to this note's unpublished status. See also the separate [sharp reach-constrained area result](../scaffold-sharp-reach-area/README.md), whose construction addresses varying area rather than the matched-area pore-size question.

## What is proved
With a fixed host cell and an annular opening gap \(r>0\), the comparison has
\[
 0\preceq C_A-C_0,\ C_B-C_0\preceq c\,r^5 I,\qquad
 0\preceq K_A-K_0,\ K_B-K_0\preceq c\,r^{1/6} I,
\]
where the notation means each tensor is separately bracketed by its baseline and baseline plus the indicated error, and the constant may depend on the fixed chamber, throat and constituent. A room-local inscribed **radius** is at least 0.44 room sides in A and at most 0.26 in B, even allowing a ball to protrude into the connecting throat on its open side. The fixed main-network channels can be chosen thin enough that no larger ball is centered outside the room; the same bounds then hold for the global radius. The opposed radius bounds yield the diameter ratio too.

The [construction and PDE proof](PROOF.md) distinguish the two bottlenecks: a single sparse solid attachment transmits vanishing strain energy, while a different tiny fluid annulus gives a quantified stress-residual bound. Run `python3 verify.py | cmp - REPLAY.txt` for the rational clearance/volume/area comparisons. The geometric and PDE arguments are analytic; no FEM inference or tissue response modeling is used.
