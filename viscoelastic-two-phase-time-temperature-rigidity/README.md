# Exact time–temperature superposition is rigid for two scalar relaxation phases

Author-checked research note; not peer reviewed. Two scalar quasistatic viscoelastic phases with fixed geometry and fixed positive relaxed moduli C_i and amplitudes M_i. Each local law has one temperature-dependent rate r_i(T)>0,

    c_i(s,T)=C_i+M_i s/(s+r_i(T)),       i=1,2.

The volume fractions both lie strictly between zero and one. Fix any nonzero macro loading direction. The two phases are individually thermorheologically simple. **On a connected temperature interval with continuous r_i(T), the effective response has exact horizontal time–temperature superposition if and only if r₁(T)/r₂(T) is constant.** No assumption is made that either phase percolates, that an intrinsic rate is visible as an effective atom, or that the composite is isotropic. This is a model result for scalar conductivity/antiplane mechanics with fixed geometry and fixed phase endpoints, not a fit to data.

### An invariant requiring only endpoint sensitivities

Let H(c₁,c₂) be the effective directional modulus for positive static phase values. Define A_i=M_i ∂_i H(C₁,C₂) and B_i=M_i ∂_i H(C₁+M₁,C₂+M₂). All four are strictly positive. For example the [directional contrast representation](../viscoelastic-fixed-volume-directional-spectral-budget/README.md) gives ∂_1 H=∫(1+(c₁/c₂−1)t)^{-2} dν(t)>0; apply the same argument with phases swapped for ∂_2. Thus strictness does not need a topology hypothesis.

The effective stiffness F has expansions

    F(s,T)=F(0)+s (A₁/r₁+A₂/r₂)+O(s²)             at small s,
    F(s,T)=F(∞)−(B₁ r₁+B₂ r₂)/s+O(s^{-2})       at large s.

The endpoint H derivatives follow by the positive-phase analytic corrector, and the endpoint values themselves are independent of T. A pure horizontal rescaling multiplies the low slope and divides the high deficit coefficient by the same factor. Therefore their product must stay constant:

    I(T)=A₁B₁+A₂B₂+A₂B₁ (r₁/r₂)+A₁B₂ (r₂/r₁).

As a function of log(r₁/r₂), I is a positive shifted cosh, with any level set containing at most two values. Continuity on a connected interval forces the ratio constant. Conversely a common rate multiplier is an exact scaling of both local laws and hence of the homogenized response. Vertical scale, or an added offset together with scale, cannot rescue exact equality when the two positive effective endpoints are already fixed and distinct.

### A quantitative, shift-invariant failure measure

If the log rate ratio traverses any interval of width L, the range of I is at least

    2 sqrt(A₂B₁ A₁B₂) [cosh(L/2)−1].

For a shifted cosh, the smallest possible range over a fixed-width argument interval occurs when centered at the minimum; if the interval lies wholly on one side, it has even larger range. This gives a topology-independent exact obstruction with coefficient values computed from two static phase sensitivity problems. It is not a uniform finite-frequency detection threshold; extracting endpoint slopes from noisy data is a different inverse problem. At just two disconnected temperatures the same invariant can have an accidental equality, and the connectedness assumption matters for the stated iff.

Earlier work, e.g. [Brinson and Knauss](https://doi.org/10.1016/0022-5096(91)90009-D), shows numerical and material examples where composites of thermorheologically simple phases are effectively complex. This note isolates an exact scalar converse under fixed endpoint assumptions, not a claim about general tensor rheology or phase changes.

Replay: python3 check.py | cmp - replay.txt. The rational check compares the invariant for an equal-volume series example at differing ratios and verifies common rescaling invariance.
