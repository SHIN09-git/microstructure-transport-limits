# A uniform-drive sweep replaces logarithmic strip inversion by linear noise sensitivity

Author self-check. Same antiplane elastic/cohesive strip and scalar, memoryless stable branch as in the [fixed-pattern off-plane result](../cohesive-offplane-sharp-log-stability/README.md); **the loading protocol changes**. This is not an experiment, nonlinear mode-I fracture result, or recovery inside a globally skipped Maxwell interval. The [global-minimum alias](../cohesive-uniform-maxwell-exact-alias/README.md) explains why the strict fixture-slope condition matters.

Let m=G/L be known, 0<h<L a fixed sensor height, and T globally Lipschitz with constant M and 2M<m. On a calibrated jump interval [D_min,D_max] suppose T has bounded C^β norm (β=1, or β=j+α with integer j≥1 and 0<α<1), with the two endpoint drive values known. With at most N uniform-drive queries and one scalar calibrated displacement read at this height per drive, the optimal sup-norm law recovery order is

    max{N^(−β), ε},

under bounded absolute read error ε. The upper procedure uses a nonadaptive equally spaced drive grid; the lower applies to both deterministic and randomized adaptive uniform-drive queries. In contrast, holding the original spatially patterned drive fixed gave [a logarithmic noise law even with spatially rich sampling](../cohesive-finite-sensors-optimal-budget/README.md). Both models presume static equilibrium, exact actuator calibration and the same constitutive branch; no real hardware has been tested.

## Scalar reduction and constructive upper bound

Under a spatially uniform imposed g, the unique equilibrium is spatially uniform: translation invariance and the previous strong uniqueness proof imply it. The displacement is linear through the strip, so a point anywhere on the line gives

    U(h)=(1−h/L)b+(h/L)g,   D=2b,   T(D)=m(g−b).

The induced scalar drive map is g(D)=D/2+T(D)/m. It is strictly increasing with slopes bounded between 1/2−M/m and 1/2+M/m in difference-quotient form. Thus a known common jump interval maps bijectively to its two known drive endpoints. The inverse b(g)=D(g)/2 is uniformly C^β for the given class (trivial for β=1, inverse-function chain rule and Hölder composition for β=j+α). A measurement error ε induces |error in b|≤ε/(1−h/L).

Take equally spaced g, locally interpolate b(g) using piecewise linear interpolation at β=1 or j-degree polynomials on adjacent blocks of j+1 grid points otherwise. The fixed-degree local Lebesgue constant is bounded (integer equispaced spacings up to scale); a local Taylor polynomial gives bias O(N^(−β)). Thus the reconstructed b and t(g)=m(g−b(g)) have uniform error O(N^(−β)+ε), including one-sided endpoint blocks. For each requested D choose a g whose reconstructed opening is nearest to D. The known visit interval, Lipschitz of the law and graph error then give the same law bound even if the interpolant is not exactly monotone. This does not require any analytic continuation or recovering unknown horizontal spatial frequencies.

## Lower bounds and adaptivity

For exact data, fix an affine positive stable descending baseline on the sampled interval; continue it outside with the same global slope bounds. For any deterministic N-read adaptive policy, run the baseline and find a largest gap between its visited openings within [D_min,D_max], of size ≥(D_max−D_min)/(N+1). Put a smooth compactly supported traction bump strictly inside the gap, of height proportional to the gap to power β. It satisfies the uniform C^β and negative-slope constraints, and can have integral zero to preserve fracture energy. It changes neither endpoint nor any queried T(D), so at each of the chosen drives the old scalar equilibrium remains the unique new one. Induction preserves the entire adaptive transcript. The gap bump gives the N^(−β) obstruction.

For randomized exact sampling use a fixed prior, not a bump chosen after the seed: put K≥4N+4 disjoint equal-width such bump supports in the interval and choose exactly one uniformly. At every fixed seed, the baseline transcript visits at most N of the supports. For the other candidates the whole transcript is identical by the same uniqueness argument. Their law sup distances are at least the common bump height, so at most one such unvisited candidate can be recovered to <half this height by that seed’s output. Success under this prior is ≤(N+1)/K≤1/4. Averaging over seeds proves the worst-case randomized lower bound without a discrete encoding assumption.

For the ε term, take an interior bump of height cε in a fixed positive-width interval. Bi-Lipschitz inversion of g(D) gives |b_1(g)−b_0(g)|≤C cε uniformly at **all** drives. For small fixed c, the midpoint record lies within error ε at each requested drive for both laws, so no deterministic or randomized policy can uniformly distinguish them. Combining the two obstructions and the upper bound gives the rate. Under the global-minimum model with slope beyond the stiffness margin one must not apply this monotone scalar inversion.

Run `python3 check.py | cmp - replay.txt` for rational geometry and budget checks. The quantitative inverse statement is in normalized readout units; gain/fixture uncertainty, uncalibrated endpoints, and a material whose cohesion differs across drives are not included.
