# A longitudinal Seebeck sign reversal from same-sign isotropic phases

Research note, author checked, not peer reviewed. This is a periodic, linear-response construction with perfect internal contacts and nondimensionalized coefficients, not a measured material, a device-efficiency theorem, or a nonlinear large-temperature result. In particular, a reversal does not imply higher thermoelectric efficiency.

**Result.** A three-phase sequential laminate with isotropic phases, equal electrical conductivity, positive open-circuit thermal conductivities and *strictly positive* local scalar Seebeck coefficients has a negative effective **longitudinal** Seebeck coefficient along its x axis. At the symmetric homogenized limit there is no x-to-y mixing of either current under x loads. The exact construction works with thermal contrast as low as 10 in the example below (the reversal is correspondingly small), and persists for sufficiently separated finite periods by strict margins. We do not claim contrast 10 is optimal. With only two isotropic phases a corresponding axis-decoupled sign reversal is impossible: the relevant effective coefficient is in the local constituent range.

## Conventions and calculation

In each spatial direction write a local pair of normalized forces (electric, thermal). Use the constitutive matrix
```
L(k,S) = [[1,S],[S,k+S²]],  k>0.
```
The local electrical conductivity is 1 and the local open-circuit thermal conductivity is k; L is positive definite with determinant k. In this sign convention the Seebeck map sends the thermal force to **minus** the electric force required for zero average electric current. Thus positive S in this matrix is positive local Seebeck coefficient.

Group the 4×4 effective law by spatial x,y, each block a 2×2 channel matrix. For a rank-one laminate with unit spatial normal n=(n_x,n_y), define its tangential arithmetic mean T and normal harmonic mean H of the constituent channel matrices (with the specified fractions). Its blocks are
```
A = T+(H−T)n_x²,   B=(H−T)n_x n_y,   C=T+(H−T)n_y².
```
This follows because tangential forces and normal fluxes are each constant within a rank-one loading: a one-variable periodic corrector with these values attains the cell energy by stationarity and convexity.

Now laminate such blocks [[A_i,B_i],[B_i^T,C_i]] in the y normal direction, with coarse fractions w and 1−w. With angle brackets denoting that weighted average, set H_y=〈C_i^(-1)〉^(-1) and Y=〈B_i C_i^(-1)〉. The x block of the resulting precursor and its cross block are
```
A_* = 〈A_i−B_i C_i^(-1) B_i^T〉+Y H_y Y^T,
B_* = Y H_y,  C_* = H_y.
```
Indeed the common normal flux and the two tangential forces determine local normal force as C_i^(-1)(J_y−B_i^T F_x); averaging solves for J_y and gives the formula.

Finally laminate this precursor and its reflection y↦−y in the x normal direction in equal fractions. In spatial blocks the mirror flips B_* and retains A_*,C_*. The top-layer calculation, with x now normal, keeps normal block A_* (both entries share exactly that normal block), and its cross block vanishes by cancellation. Accordingly the effective x-axis Seebeck coefficient, with no electric current, is exactly A_*[electric,thermal]/A_*[electric,electric]. This is a longitudinal ratio even if the thermal test is specified by no transverse heat flux rather than no transverse gradient, because the homogenized x and y blocks decouple.

Adding the same scalar c to every phase S shifts the effective open-circuit Seebeck tensor by c times identity in spatial coordinates. To verify this, write the energy as |F_E+S F_T|²+k|F_T|² in the phase. Replacing S by S+c is the same as replacing the electric potential by electric potential+c thermal potential. This change is an invertible linear map of the pair of periodic correctors, so the same congruence applies exactly to the homogenized quadratic energy.

## Three rational examples

In each row start with L(1,0), L(k_1,1), L(k_2,0). Inside precursor type 1 use high fraction f_1 for L(k_1,1), and in type 2 high fraction f_2 for L(k_2,0). The other fraction is always L(1,0). Then shift every S by c as above. All normals are exact unit vectors. If k_1=k_2 the two high phases remain distinct because their Seebeck entries differ.

| k_1,k_2 | n_1 ; n_2 | f_1,f_2 ; w | shift c | effective x value before shift | shifted sign certificate |
|---|---|---|---:|---:|---:|
| 4,1000 | (3,4)/5 ; (−9,40)/41 | 1/2,1/2 ; 1/2 | 1/20 | −2542145750/28359716017 | <−0.039 |
| 9,20 | (4,3)/5 ; (−3,4)/5 | 1/4,3/4 ; 1/10 | 1/250 | −137714867/15894437752 | <−0.0046 |
| 10,10 | (45,28)/53 ; (−20,21)/29 | 1/4,3/4 ; 1/20 | 1/4000 | −2089430587722628/4137394942221671035 | <−0.00025 |

The phase values are c,c+1,c, hence all positive. The numbers use the full coupled transport matrices, not a small-Seebeck linearization. The last column is a strict rational inequality (decimals serve as terminating rational thresholds).

To realize the limiting calculation by nondegenerate periodic scalar phases, use the outer laminate on a unit torus, the middle layers repeatedly within each outer slab, and the innermost fine layers with the corresponding primitive integer normal in each middle subslab. Take the inner period to zero at fixed middle period, and only then take the middle period to zero. The standard iterated local periodic homogenization of uniformly positive quadratic cell energies gives these successive limits; each slab boundary has measure zero and does not introduce a separate surface law. All tensors are uniformly elliptic for these fixed finite constants, so the effective matrices and the open-circuit Schur calculation are continuous along the sequence. The strict signs therefore hold in some actual finite-scale periodic approximants, with no asserted bound on the necessary period ratios or exact axis decoupling in a generic approximant. The same example extends to three dimensions by making the phases independent of the third coordinate; transverse-coordinate averaging preserves the planar cell problems.

## Why a two-phase axis-decoupled example cannot do this

Simultaneously diagonalize the two positive channel matrices by a common invertible channel congruence: in transformed variables they are I and diag(r,s), with r,s>0. This also transforms periodic correctors and produces two independent scalar spatial conductivity problems. Let K(t) be the effective scalar tensor for local values 1,t in the same phase geometry. For r≥s, the variational principle gives K(r)≥K(s) and K(r)/r≤K(s)/s in Loewner order (compare the rescaled scalar fields pointwise). If r>s, define
```
G1=(r K(s)−s K(r))/(r−s),   G2=(K(r)−K(s))/(r−s).
```
Both are positive semidefinite. Undoing the congruence shows each spatial-pair block of the coupled effective law equals the corresponding entry of G1 times original phase-1 matrix plus that of G2 times original phase-2 matrix. If r=s, the law is just phase-1 channel matrix times K(r). For an axis e with no spatial cross coupling to other axes, the longitudinal open-circuit coefficient is then a convex combination of the two local S values with weights proportional to the quadratic form e^T G_i e times phase electrical conductivity. In a general anisotropic two-phase material, the same decomposition also bounds the spectrum of the Seebeck map in the electric-conductivity metric; it does not automatically bound every Euclidean entry of that non-symmetric map without axis decoupling. No two-phase lower bound for the full unaligned Euclidean experiment is used here.

## Sources and replay

- [Bergman and Levy, thermoelectric properties of a composite medium](https://doi.org/10.1063/1.349830) is the primary two-phase decoupling and bounding reference; the reflect-and-stack three-phase sign example does not contradict its figure-of-merit results.
- [Asymptotic homogenization of 3D thermoelectric composites](https://www.sciencedirect.com/science/article/pii/S0022509614002464) analyzes the thermoelectric constitutive context and separation of scales. This note is only about a prescribed uniformly positive linearized law.
- [Enhanced thermoelectric cooling through material anisotropy](https://doi.org/10.3390/ma12132049) studies a transverse composite and reports a sign switch with opposite-sign constituents. Here both the same-sign constituents and the spatially decoupled longitudinal axis are essential to the question. No priority claim.
- Run `python3 check.py | cmp - replay.txt`. The replay uses only Python's exact fractions, including the common shift and the complete matrix operations.
