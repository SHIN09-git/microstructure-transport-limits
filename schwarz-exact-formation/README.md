# Effective conductivity of the exact Schwarz P and D interfaces is strictly below the symmetric one-pole formula
Research working paper with reproducible directed bounds. Author self-check; not independently reviewed. Bogdan (2026, §6/S3.7) first raised the qualitative disagreement we are aware of; this note contributes quantitative checks on the exact P and D geometry.
## Result
For the analytically defined exact Schwarz primitive (P) and diamond (D) surfaces, consider one unit cubic period of their two labyrinth phases. One phase conducts with coefficient 1 and the other with coefficient η, with 0≤η≤1. By cubic symmetry the effective tensor is scalar. Let k_P(η) and k_D(η) denote the scalar coefficients and let
\[
B(\eta)=\frac{1+4\eta+\eta^2}{3(1+\eta)}.
\]
The following certified one-sided bounds hold for this continuum model, conditional on the stated binary64 implementation model for the checker:
| Geometry | Upper bound at η=0 | Lower bound for F=1/k(0) | Lower bound for B(10⁻⁴)−k(10⁻⁴) |
|---|---:|---:|---:|
| Exact Schwarz P | 0.3321280 | 3.01088769 | 0.00117298 |
| Exact Schwarz D | 0.3331049 | 3.00205765 | 0.00016418 |
Both anchor energies are strict within the reported outward decimal precision (see exact rational endpoints in checker). No informal numerical equality, reconstructed voxel threshold or trigonometric surrogate is used for the geometry. The trial *fields*, not phase geometry, are finite Fourier polynomials.
The contrast separation implies a strictly positive spectral variance, and by the phase-interchange symmetry the same one-pole formula is strictly an upper bound for every positive contrast other than η=1. The checker only supplies the numerical sizes shown above, not precise numerical values of either conductivity, an ordering of their conductivities, or inferences about general triply periodic minimal surfaces. Reciprocal contrasts are equivalent after swapping the phases and renormalizing the high coefficient.
## What this corrects
Torquato and Kim [Acta Materialia, 2024, Eq. (30)](https://arxiv.org/html/2405.00057v2#S3.SS1) identify B as exact for the P and D surfaces. Their §5.2, Eq. (57) then uses an exact formation factor of 3 for its permeability approximation. For these two exact surfaces F>3, so the 1/F multiplicative term alone is smaller than stated in that approximation, by at least (1−3/F_lower): about 0.36% for P, 0.068% for D. This does **not** change a Stokes-flow measurement or certify a change of a reported model ranking. The [earlier numerical study](https://doi.org/10.1063/1.1611631), §IV.A.1, calls the agreement approximate within simulation error, not a proof; nothing here claims effective-property values at all of their particular simulated contrasts to the reported precision.
[Bogdan's preprint](https://arxiv.org/pdf/2611.29402), §6 and S3.7, already highlighted the conflict and presented a qualitative smooth-interface obstruction based on Hopf's lemma and the Gauss map. Our approach does not recreate that proof, assert priority on qualitative exclusion, or solve its different problem about separation from arbitrary hierarchical laminates. It supplies explicit finite rigorous gaps for the two original geometric cases through an alternative spectral/variational verification route.
## Reproduction outline
Run `sh replay.sh` from this directory with Python 3.12 and NumPy 2.3 (no network). On the reference one-core run each full geometry check took roughly 1–2 minutes. Raw floating printed endpoints can differ in their last digits across IEEE binary64 implementations; the conservative pass thresholds are the certificate.

1. Verify branch anchors, exact Gauss–Legendre nodes/weights, and the chart's analytic error envelope.
2. Run P and D Fourier checkers with 22-node Gauss rule, 128 panels per axis, and block length 48. Their inputs are exact Weierstrass charts and known cube symmetries. The two numerical bounds include outward a posteriori ball arithmetic for evaluation/roundoff and an independent analytic bound for quadrature truncation.
3. Feed the guaranteed Fourier boxes through exact Fraction quadratic energies. D uses complex coefficient symmetry; both checks are independent of how the fixed trial vectors were selected.
Requires Python 3.12 and NumPy binary64 available in the test environment; no SciPy is required for the certification path. Keep assertions on. The proof appendix explains all symmetries, denominators, and precise scopes. See [proof audit](PROOF.md), [reference replay](REPLAY.txt) and [file hashes](SHA256SUMS). This result has not yet been peer reviewed.
