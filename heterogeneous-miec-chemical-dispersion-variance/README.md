# Chemical dispersion equals a weighted spread of local carrier fractions

Author-checked research note; not peer reviewed. This is a heterogeneous version of the [symmetric](../symmetric-miec-contact-identifiability/README.md) and [asymmetric](../asymmetric-miec-isospectral-compensation/README.md) two-rail model, with arbitrary bounded spatial profiles in one dimension. The model neglects displacement, space charge and side reactions. [Jamnik, 2003](https://doi.org/10.1016/S0167-2738(02)00183-2) discusses how grain boundaries can introduce Warburg-like impedance. This note does not assign a measured arc to a grain boundary; it isolates an exact terminal invariant in the stated reduced class.

Let σᵢ(x),σₑ(x),c(x) be real positive and bounded above and away from zero on [0,L]. Put S=σᵢ+σₑ, t=σᵢ/S, A=S t(1−t). At each separate end let Q_j>0 be the total of the partial contact resistances and a_j∈(0,1) the ionic split when the two rail potentials coincide. Write Rₚ,j=Q_j a_j(1−a_j). Then
     
    Z(∞) = ∫₀ᴸ S(x)^{-1} dx + Rₚ,L + Rₚ,R,
    Z(0)−Z(∞) =
       min_θ [ ∫₀ᴸ (t(x)−θ)²/A(x) dx
               + Q_L (a_L−θ)² + Q_R (a_R−θ)² ].

Moreover |Z(iω)−Z(∞)|≤Z(0)−Z(∞) at every real positive frequency. **There is no chemical dispersion exactly when the bulk fraction is a.e. constant and both contacts have that same split.** In particular even contacts matching the adjacent layers do not hide dispersion from a changing bulk fraction. Neither absolute carrier conductivity field nor chemical capacitance profile can be inferred from this scalar spread.

### Weak transfer and spectral bound

Let v=Uₑ−Uᵢ and J be total current. The relative rail relation is jᵢ=tJ+A v′. The weighted potential W=(1−t)Uₑ+t Uᵢ gives W′=−J/S−t′v when t is smooth, with the usual trace/jump version otherwise. On H¹(0,L) define the coercive form and the real forcing functional

    a₀(v,w)=∫ A v′w′ + v(0)w(0)/Q_L + v(L)w(L)/Q_R,
    F(w)=−∫ t w′ + a_R w(L)−a_L w(0).

The weak balance of inter-rail chemical current is a₀(v,w)+s∫ c v w=J F(w). This follows by integrating the rail equation and terminal contact conditions, and uses only bounded measurable bulk coefficients. The terminal voltage with unit current is the baseline above plus F(v): for smooth t, the correction is ∫t′v plus (t(0)−a_L)v(0)+(a_R−t(L))v(L), which is exactly F(v); the weak form covers jumps by keeping t inside the integral. With the positive storage inner product ∫c vw, the excess transfer is a collocated resolvent and has a nonnegative spectral representation. Since F is form-bounded, its weighted measure is finite and, because the Robin form has a spectral gap, its zero-frequency value is finite. Dominated convergence yields vanishing excess at positive real infinity (and along iω); the inequality follows from |(r+iω)^{-1}|≤1/r for its positive spectrum.

### Exact value at zero

At s=0 the excess is the squared dual norm ||F||² in a₀. The isometric map

    w ↦ (sqrt(A) w′, w(0)/sqrt(Q_L), w(L)/sqrt(Q_R))

has as its range the closed hyperplane given by w(L)−w(0)=∫w′. Every vector in that hyperplane is attained by integration. As θ varies, the whole affine line of ambient representing vectors for F on the hyperplane is

    ((θ−t)/sqrt(A), sqrt(Q_L)(θ−a_L), sqrt(Q_R)(a_R−θ)).

Its minimum squared norm is exactly the squared norm of F on the hyperplane, proving the formula. The minimizer is the weighted mean of t over the bulk with weights 1/A and the two contact splits with weights Q_j. Thus zero dispersion has precisely the stated constant/same-split characterization. It is independent of c(x); differences in chemical capacitance alter spectral placement, not this total contrast. Equivalently θ is the steady-state ionic share of the conserved total current.

### Exact two-layer example

Take two unit-length layers with S=4, t₁=1/4,t₂=3/4 and choose Q_L=Q_R=1, a_L=t₁ and a_R=t₂. The contacts individually match their adjacent layers, but the weighted mean is θ=1/2. The bulk contribution is 1/6 and the contact contribution 1/8, so the chemical dispersion has total height 7/24. Independently, the DC rail resistances are both 7/3, giving Z(0)=7/6, and the high-frequency intercept is 7/8. The example has positive exact resistors; no assumption about c beyond positivity is needed.

Replay: python3 check.py | cmp - replay.txt.
