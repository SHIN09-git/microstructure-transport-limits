# Exact continuum brackets for the periodic checkerboard change in conductivity

Author-side numerical certificate for the model in [the periodic proof](../grain-periodic-checkerboard-exponents/README.md) and [its quantitative critical crossover](../grain-checkerboard-calibrated-critical-crossover/README.md). We use one 2×2 equal-square period, unit low-phase conductivity, and common normal interface resistance r. All inputs are ideal and dimensionless. No sample or measured interfacial resistance enters.

The replay gives brackets for (mathcal K(0)-mathcal K(r)), using the planar checkerboard perfect-contact value (mathcal K(0)=sqrt{k}) and independent upper/lower continuum trials at r>0. For contrast k=9, the rigorously enclosed ratio ((mathcal K(0)-mathcal K(r))/r) strictly increases across the three tested resistances:
     
     r=1/128:      [25.8277, 26.1103]
     r=1/1024:     [42.3967, 44.9393]
     r=1/8192:     [58.1136, 79.1719].
     
The same replay gives brackets for k=4 and the exact critical contrast (1+√2)^2. Coarse absolute continuum gaps become appreciable relative to the small difference at the finest listed r; the tables do not measure the asymptotic amplitude or prove the asymptotic theory by extrapolation.

## Two finite-energy trials

Use tensor-product bilinear cells inside each square, locally graded geometrically to corners with dyadic coordinates. For the primal trial choose separate continuous bilinear potentials inside each grain, permitting boundary jumps. Their periodic copies include the affine displacement for a unit x load. The exact bulk and jump energies give an **upper** bound on K_xx. For the complementary trial choose a global periodic continuous bilinear stream function, add its rotated gradient to the constant e_x flux and include the interface normal flux penalty. It is divergence-free, of mean e_x, and gives an **upper** bound on R_xx. The phase geometry and all equal interface parameters have quarter-turn and reflection symmetry, so R_xx=1/K_xx here and the reciprocal is the desired lower bound. No such reciprocal assertion is used for an arbitrary load in a nonscalar tensor.

Sparse floating-point solves propose candidate coefficients; they are rounded to dyadic rationals with denominator 2^25. The trial energies are then evaluated as exact rational values: on each rectangle use the exact endpoint quadratics for its bilinear gradient with width/height factors, on each interface integrate its jump polynomial or squared normal derivative exactly. The code guards fixed-width array sums and accumulates the resulting weighted values as arbitrary-precision fractions. The square-root factor at critical contrast is enclosed by two rational approximations to √2, whose squares are verified exactly; monotonicity in k is used for the trial brackets there. The array of aspect ratios consists entirely of powers of two, so grouping by their integer exponents does not approximate any mesh weight. All decimals are outward rounded.

Run `OPENBLAS_NUM_THREADS=1 python3 check.py | cmp - replay.txt` (NumPy 2.3.5 and SciPy 1.17.0). The calculations are independent of the sparse solver residual in the sense that the rounded trial values alone certify the inequalities; differences in solver/library versions can shift the last displayed decimals. This model certificate is not a microscopy reconstruction, a journal claim, or a finite approximation to an unknown physical system.
