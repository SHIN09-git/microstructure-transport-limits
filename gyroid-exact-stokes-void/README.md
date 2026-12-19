# An exact-geometry Stokes upper certificate for the Schoen Gyroid

**Author-self-checked stage note; not independently reviewed or experimentally validated.** For the exact Schoen G at nominal half porosity, the periodic no-slip Stokes model gives the strict bound
\[
   k_G/L^2 < 0.003322 ,
\]
where \(L\) is the side of the conventional cubic period and the viscosity factor has been removed. This independently brackets the upper-bound scale obtained by halving the whole-period Eq. (59) trial of Torquato–Kim. It is neither a tighter claim than that rounded \(0.0032937\) value nor a numerical value for \(k_G\) or a comparison between actual permeabilities. No nodal isosurface, finite-element solution, or experiment enters the bound.

## Relation to prior work

- [Torquato–Kim, Acta Materialia (2024)](https://doi.org/10.1016/j.actamat.2024.120142), Eq. (59), Table 5, Appendix A; [pore-only trial and exact phase-interchange specialization](../tpms-phase-inversion-stokes-void/README.md). The principle goes back to Rubinstein–Torquato; the relative factor of two is not invented here.
- [Schoen, §5](https://www.schoengeometry.com/e-tpms.html) gives the exact Bonnet angle; [Hernández, Eq. (3) and §4](https://arxiv.org/html/2612.22405) gives the analytic threefold/fourfold charts and the G conventional scale. This is a numerical certificate for that exact shape, not a new description of it.
- The shared chart enclosure and Gauss inputs are explained and checked in the earlier [Schwarz appendix](../schwarz-exact-formation/PROOF.md) and rational [constant checker](../schwarz-exact-formation/verify_constants.py). The G mode orbit and all higher-mode tail accounting below are calculated anew. No priority claimed.

See [audit](PROOF.md). Reproduce with Python 3.12, NumPy, binary64 round-to-nearest, assertions enabled:

    python3 check.py
    sha256sum -c SHA256SUMS

The last line is an exact rational comparison. Floating center diagnostics can vary slightly across compliant platforms; the checks use positive margins, not printed-decimal equality. No web access or proprietary solver is needed to run check.py.
