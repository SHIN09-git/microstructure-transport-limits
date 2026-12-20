# A radial viscoelastic support can be exactly aliased by an electrical Debye arc

Author-side checked mathematical result, not independently reviewed or experimentally verified. This extends the [radial-sphere model](../chemoelastic-sphere-clamp-impedance/README.md), not a resolved composite electrode.

## Transfer and passive realization

In the homogeneous isotropic radial quasistatic sphere let a=3K, B=9Kβ²>0, where K is the bulk modulus and β the scalar eigenstrain coefficient. The local chemical slope is L=χ+B(4G/3)/(K+4G/3), with G the shear modulus and χ the unstressed slope. For zero initial perturbation, use a linear hereditary support with transformed radial traction −S(p)u(R,p)/R. The spatial elasticity equilibrium at each positive Laplace frequency p is exactly the spring problem with spring S(p). The resulting chemical potential is μ=Lc+[χ+Y(p)−L]c̄ with Y=B S/(a+S). The spatially constant mean term changes no bulk diffusion equation, prescribed concentration flux or mean-free response. The average concentration has transfer 3/(Rp) from uniform inward flux. With identical electrical/contact terms,

    (Rp/3)(Z_S(p)−Z_free(p)) = Y(p) = B S(p)/(a+S(p)).

In the passive bounded generalized Maxwell class S(p)=S₀+∫p/(p+κ)dν(κ), S₀≥0 and ν finite and nonnegative on (0,∞), S is a bounded complete Bernstein function (CBF). The map z↦Bz/(a+z) preserves the upper half-plane and the nonnegative real axis, hence Y is CBF and Y/p Stieltjes. Conversely every nonnegative CBF Y with sup_{p>0}Y(p)<B is realized in this class: S=aY/(B−Y) again maps the half-plane and positive axis as required, and is bounded. A nonconstant CBF has strictly positive imaginary part in the upper half-plane, so no zero of the denominator occurs off the negative real cut; constants follow directly. Known a and B then give |S(Y₁)−S(Y₂)|≤a|Y₁−Y₂|/(B ε²) on |B−Y_i|≥εB; a Z-difference error must first be rescaled by R|p|/3. If β=0 there is no mechanical readout.

For S(p)=S₀+(S∞−S₀)p/(p+κ), substitution gives

    (R/3)(Z_S−Z_free) = Y₀/p + (Y∞−Y₀)/(p+κ_eff),
    Y_i=B S_i/(a+S_i),  κ_eff=κ (a+S₀)/(a+S∞).

Consequently a purely elastic support S₀ and a passive electrical parallel RC element in series have exactly the same whole-frequency terminal response as the viscoelastic support with no such electrical element. Only within this model; the equality does not identify the origin of a real cell's arc.

## Three additive controls still leave an exact ambiguity

Suppose one can add calibrated springs 0<s₁<s₂ to an unchanged unknown S (no known absolute or free support), with no other changes. Write T=a+S and P=aB. Rescaled impedance differences relative to S are Δ_i=P s_i/[T(T+s_i)]. Thus q=(Δ₁/Δ₂)(s₂/s₁)=(T+s₂)/(T+s₁), T=(s₂−q s₁)/(q−1), and either Δ determines the constant P.

Even whole transfers for all added s≥0 do not recover a,B,S,χ individually. Fix T,P,L and mobility; take a nearby a'>0, B'=P/a', S'=T−a', χ'=χ+B−B'. At any strict original choice with S₀>0, small perturbations preserve positivity and 0<L−χ'<B'. Choose K'=a'/3, G'=(3K'/4)(L−χ')/[B'−(L−χ')], β'²=B'/(9K'). Then the local slope L is unchanged and the mean coefficient is χ+B−P/(T+s) for both sets. Thus absolute, not merely differential, transfer functions coincide at all p and s. An independent K or absolute S at one p breaks this particular ambiguity.

The general analytic criterion is classical, see Schilling, Song and Vondraček [Theorem 6.2](https://doi.org/10.1515/9783110269338). The contribution here is its radial chemoelastic application, the terminal Debye alias and the additive-control limit, without a priority claim. Run python3 check.py and compare its stdout with replay.txt; the exact algebra supports the general result.
