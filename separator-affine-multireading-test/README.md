# Exact finite-matrix tests for an affine separator compression curve

Author self-check, extending the [positive affine spectrum](../separator-affine-spectral-prediction/README.md) and [sharp two-reading bounds](../separator-porosity-two-reading-sharp/README.md). This tests whether several normalized readings could arise from the ideal affine-only model. It is not an automatic classification of compression mechanisms. The finite moment characterization uses the classical one-dimensional Markov–Lukács theorem, as discussed in [Curto and Fialkow](https://cs.newpaltz.edu/~fialkowl/files/rhpub.pdf).

## Direct finite moment test

Let H be the straight-column contribution and A the mean local conductivity. The earlier spectral result represents (F(t)-H=int f_t(u)d
u(u)), where (f_t(u)=t u/[1-(1-t)u]), u∈[0,1]. Fill any unused budget with mass at u=0, so that (
u([0,1])=A−H). For m readings at distinct t_i∈(0,1) and a baseline at t=1, define
     
     D(u)=∏_(i=1)^m [1−(1−t_i)u] >0   on [0,1].
     
Set (dzeta=d
u/D(u)), and let z_j be moments of ζ up to degree n=m+1. The measured constraints are **linear**:
     
     ∫ D(u) dζ = A−H,
     ∫ u D(u) dζ = F(1)−H,
     ∫ t_i u D(u)/[1−(1−t_i)u] dζ = F(t_i)−H      for each i.
     
Each written integrand is a polynomial of degree at most n. Measurement intervals give linear inequalities, and interval-valued H and A can be handled as additional linear variables. The same scheme computes the tight target range under this moment model by adding its denominator factor, then minimizing/maximizing its corresponding linear measurement over the feasible moments. This is finite-dimensional; it does not require estimating the spectral density or numerically inverting a curve.

The exact moment feasibility conditions for ζ on [0,1] are:
     
* If n=2d, positive semidefiniteness of ([z_{i+j}]_(0..d)) and ([z_{i+j+1}−z_{i+j+2}]_(0..d−1)).
* If n=2d+1, positive semidefiniteness of ([z_{i+j+1}]_(0..d)) and ([z_{i+j}−z_{i+j+1}]_(0..d)).
     
Necessity is integrating a square or an interval-localized square. Sufficiency follows by Markov–Lukács: every nonnegative polynomial through the indicated degree is a sum of exactly those square terms (for odd degree use the u and 1−u factors). A functional nonnegative on that cone lies in the compact-interval moment cone by separation. The cone is closed because the moment vectors of points in [0,1] form a compact set in the hyperplane z₀=1 and scaling is bounded when z₀ is bounded. This also yields finitely supported representations by finite-dimensional convexity. Conversely recover (
u=Dzeta). The [parallel tilted chamber constructions](../separator-porosity-two-reading-sharp/README.md) show realizability in the periodic model closure; endpoint atoms can represent limiting geometries rather than exact prescribed media. Thus, for fixed input summaries in this closure, acceptance is compatibility and not evidence of morphology uniqueness.

## Why checking concavity is insufficient

In units (A−H=1), take H=0 and the synthetic readings (F(1)=1/4), (F(1/2)=9/50), (F(1/4)=7/50). They obey the ordinary monotonicity and finite-sample concavity constraints, the sharp single-reading affine range, and the one-baseline porosity budget bounds. But their moment linear equations force
     
     (z₀,z₁,z₂,z₃)=(19/10,24/25,4/5,58/75).
     
The 1−u localizer determinant is −1/1875; equivalently the observed linear functional assigns a negative value to the pointwise nonnegative polynomial ((1-u)(u-8/47)^2). This gives an exact rejection certificate, not a floating optimization status. For uncertain measurements the same polynomial can be tested against the entire reported interval (the synthetic witness remains negative when all four constraints move by up to 10⁻⁵); exact rational verification remains distinct from a numerical SDP flag.

## Real endpoint context and what would improve it

[Kücher et al. (2025), Figs. 4 and 7 and their captions/discussion](https://doi.org/10.1149/1945-7111/ade47b) report experimental mechanical thickness changes and ionic MacMullin ratios taken from a separate impedance setup. At fixed temperature their definitions give normalized conductivity ratio N_M(initial)/N_M(final). Using just the **printed approximate** 40 °C endpoint values for 5 MPa yields:
     
     material       thickness ratio λ   conductivity ratio nominal   affine floor λ²
     glass fiber          .314                  .6250                     .0986
     WPS                  .790                  .6667                     .6241
     Celgard 2325         .930                  .8696                     .8649
     Celgard 2500         .940                  .9033                     .8836
     
These nominal endpoints do **not** violate the basic one-reading lower bound. The 2325 margin is small and is not an uncertainty claim. This control deliberately contrasts with the five exclusions in [the separate Permatasari simulation-table audit](../separator-affine-transport-envelope/README.md). The experimental article does not thereby show affine deformation: porosity changes, separate measurement fixtures and nominal averages already limit the interpretation. Appropriate next inputs are paired replicate thickness and corrected ionic-resistance curves along one loading history, an uncertainty range for electrolyte conductivity if needed, and a conservative straight-column/porosity range from registered images. With these values one could test the finite-matrix inequalities, or directly reject a reversible state-only affine readout if two equilibrated histories have the same measured geometry inputs and incompatible response bounds. No author contact, raw-data request, or new measurement was made.

## Replay

Run `python3 check.py | cmp - replay.txt`. It reconstructs the four forced rational moments, tests the nonnegative-polynomial failure, and reproduces the approximate published endpoint arithmetic with each figure's definitions. Neither the interval moment theorem nor the stated endpoint compatibility asserts a material failure or laboratory validation.
