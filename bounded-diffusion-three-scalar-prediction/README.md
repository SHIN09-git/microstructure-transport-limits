# Three scalar measurements give sharp spherical diffusion predictions

Author self-check, ideal pure-sphere parallel diffusion, no cell experiment, kinetics, noise calibration or priority claim. Use the established [spherical bounded-diffusion kernel](https://doi.org/10.1149/2.023301jes). The earlier [geometry-equivalence note](../bounded-diffusion-geometry-equivalence/README.md) shows why this prediction result is explicitly **not** an inference for unknown mixtures of geometric types.

Let ν be the positive area times sqrt(D) measure of normalized diffusion length τ=R/sqrt(D) on known 0<a<b with support [a,b]. In a consistent concentration-potential normalization the total admittance is Y(s)=x∫[coth(τx)−1/(τx)]dν(τ) for x=sqrt(s). The three scalar summaries

    A=∫dν,    B=∫dν/τ,    C=∫τ dν

are respectively the high-x leading coefficient, minus the high-x constant, and three times the low-s slope (the active volume is C/3). A and C may also be available from geometry for known common D; B is an exact modeled spectral coefficient, not a free calibrated reading. No finite-band stability for estimating these three is assumed.

**Result.** Among all ν with these three exact summaries and window, there are two explicit at-most-two-radius designs attaining the sharp minimum and maximum of Y(s) at every positive real s, simultaneously. The same pair attains sharp minimum and maximum step currents at sufficiently early times, and **their roles reverse at sufficiently late times**. As a result, the ordering of two complete positive-real Laplace-domain responses need not be the pointwise ordering of their step-current curves.

## Constructing both designs

Write dλ=dν/τ. Its first three moments are (B,A,C). The left-endpoint Radau measure λ_L places nonnegative weights on a and q_L=(C−aA)/(A−aB); the right-endpoint measure λ_R uses q_R=(bA−C)/(bB−A) and b. Solve each pair of weights using total B and first moment A; by the node formulas the last moment C is then matched. Nodes belong to [a,b] since each q is the mean under the corresponding positive tilted weighting (τ−a)λ or (b−τ)λ. Weights are nonnegative: q_L≥A/B and q_R≤A/B by the nonnegative variance of λ, with equality only in a point case. If tilted mass vanishes, λ is the single corresponding endpoint; other zero-weight or coincident-node cases follow by continuity. The corresponding physical measures are ν_L=τ λ_L and ν_R=τ λ_R.

For a scalar integrand g(τ) against λ, Hermite interpolation of degree two at one endpoint (multiplicity one) and its corresponding internal node (multiplicity two) gives errors of sign g''' times (τ−endpoint)(τ−node)². Since the interpolant integral is fixed by A,B,C, if g'''≤0 on the window then ν_R gives the lower and ν_L the upper value, and if g'''≥0 roles reverse. Both measures are feasible, so the resulting bounds are sharp.

## Laplace admittance at all positive real frequencies

Use g(τ)=τ coth(xτ)−1/x; then Y/x=∫g dλ. For u=xτ, the third derivative of u coth(u) has sign of 3 coth(u)−u(3 coth²(u)−1), always negative. In fact z=tanh(u)∈(0,1) and artanh(z)−3z/(3−z²) is positive since its derivative is 4z⁴/[(1−z²)(3−z²)²] and it starts at zero. Hence for every s>0, Y_R(s)≤Y(s)≤Y_L(s). This is scalar order on **positive real s**; it is not a joint rectangular bound on complex EIS components.

## Potential-step current at early and late times

The time-domain kernel per ν for a unit boundary step is

    J(t,τ)= (2/τ) sum_(m≥1) exp(−π² m² t/τ²)
           = (1/sqrt(πt)) [1+2 sum_(m≥1) exp(−m²τ²/t)] −1/τ.

The first expression follows from the partial fractions of coth in Y/s (or the radial diffusion eigenmodes); the second is the Gaussian Poisson identity. Differentiation with respect to τ term-by-term is justified uniformly on the compact interval for any fixed t>0, since every differentiated summand is bounded by a polynomial in m times a decaying Gaussian. The ideal model is at the level of a linear concentration-like boundary step, not a current-controlled finite pulse or nonlinear cell cycle.

The integrand against λ is τ J(t,τ). For early times use the image representation; the third derivative of τ exp(−uτ²) is −2u exp(−uτ²) times [3−12uτ²+4(uτ²)²], negative whenever uτ²≥3. Thus for t≤a²/3, the constant/linear terms vanish under the third derivative and ν_R ≤ ν ≤ ν_L in step current. At late times the eigenmode representation has third derivative of exp(−v/τ²) equal to (4v/τ⁵) exp(−v/τ²) times [2(v/τ²)²−9v/τ²+6], positive whenever v/τ²≥4. Thus for t≥4b²/π² the exact extremal step currents reverse: ν_L gives the lower value and ν_R the upper. These are sufficient time cutoffs, not claimed optimal. Without a common third-derivative sign the middle-time moment constraint still exists but these two designs need not be extremizers there.

Example [a,b]=[1,4], (A,B,C)=(1,2/5,14/5): the right rule is (3/5)δ2+(2/5)δ4 and the left rule (1/10)δ1+(9/10)δ3. These are the earlier two nonidentical pure-sphere spectra with identical complete algebraic high-frequency expansions. Their exact Laplace admittances are strictly ordered for positive s, but their step currents must cross at least once by strict opposite bounds in the early/late regimes and continuity. This is not an exhaustive claim about crossover count or about experimental readout noise.

Run `python3 check.py | cmp - replay.txt`. Rational checks verify both moment matches and derivative-polynomial sign thresholds; simple numerical examples illustrate (not prove) the order reversal.
