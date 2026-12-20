# Even complete linear electrochemical data can miss a nonlinear hidden pathway

Author-checked, finite-state mathematical counterexample, not independently reviewed or fitted to measurements. This is deliberately **outside** the unicyclic models where the previous notes prove identifiability. It asks whether agreement of steady polarization and all small-signal frequencies alone guarantees nonlinear mechanism equivalence. The answer below is no even with detailed-balance internal transitions. The readout is a *marked catalytic event* that need not change the retained state (a standard Markov-additive construction). This is not an assignment of elementary electron counts to unmarked transitions, nor a proposed mechanistic model of a real catalyst. It responds to the distinction between intrinsic kinetics, coverage and readout emphasized in [the Tafel microkinetic literature](https://doi.org/10.1038/srep13801) and [general impedance analyses](https://www.sciencedirect.com/science/article/abs/pii/S002207289700466X).

## Construction

Use u∈[1,2], visible probabilities p(u)=(1,u,u²)/(1+u+u²), and split each of the three states into two substates of equal equilibrium mass π_i±=p_i/2. Use column generators on six states. Let D=diag(π), Q₀=π1ᵀ−I, and choose the fixed hidden difference w=e_(1+)−e_(1−). Duplicate the vector ℓ(u)=(u²,−2u,1) on both substates of each visible state, and call that six-vector L. Put g=D L and

    H = κ (w gᵀ + g wᵀ) D^(-1),      Q_κ=Q₀+H.

Choose for example κ=1/1024. The vector g has zero sum because ℓ·p=0; w also has zero sum. Hence columns of H sum to zero. Its entries have magnitude at most 32κ (use |L|≤4, D_ii≥1/14, |g_i|≤2), below every off-diagonal baseline Q₀ entry. Thus Q_κ is an irreducible Markov generator. Moreover Q_κD is symmetric, so both generators satisfy detailed balance with the same π. We have Hπ=Hπ'=0 because ℓ·p=ℓ·p'=0 and the hidden split has equal π and π' in each pair.

Use positive mark intensities 3+h+w, where h is one on the two substates of visible state 3 and zero elsewhere. Mark firings are counted in the observed current and leave the coarse state unchanged. For occupancy vector X the normalized mean output is 3+(h+w)ᵀ X. This fixed output is nontrivial and varies with u at steady state. It is identical between the models for every u.

## Identical linear spectra and state responses

In both cases the potential drive for small perturbations is Q'(u)π=−Q(u)π', by differentiating stationarity. Since Hπ'=0 and Q₀π'=−π', the drive is π' and it relaxes in the same one-dimensional eigenspace of eigenvalue −1 for both generators. The full first-order **state** response is π'/(z+1) per unit potential modulation, at every bias and complex frequency z (away from the resolvent pole). The mark-current admittance therefore agrees identically, with a nonzero visible contribution p_3'/(z+1). Neither adding more linear frequencies nor monitoring the first-order state responses can distinguish the two models.

## A finite step and its nonlinear signature

At any u≠u_old, initialize both generators at π(u_old), then change the drive to u. The first difference in output time derivative is

    (h+w)ᵀ H(u)π(u_old)
        = κ ||w||² (u_old−u)²/(1+u_old+u_old²) >0.

Here wᵀD^(-1)π(u_old)=0 by the equal split and Lᵀπ(u_old) is the displayed square. Thus a finite voltage step distinguishes the models already in a term quadratic in step size, with the original first-order neighborhood unchanged.

There is also a second-harmonic distinction for any nonzero imaginary frequency. Expand occupancies under formal input u+a exp(zt) as π+aφ exp(zt)+a²ψ exp(2zt)+…, where this coefficient convention has no factorial in ψ. The zero-sum linear response is φ=π'/(z+1) and the baseline second coefficient is ψ₀=π''/[2(2z+1)]. Differentiating Hπ=Hπ'=0 gives H'π'=−Hπ'' and H''π=Hπ''. Substituting the two expansions yields

    (2z I−Q_κ)(ψ_κ−ψ₀)
       = z² Hπ'' /[(z+1)(2z+1)],
    Hπ'' = κ w·[2/(1+u+u²)].

The first expression acts on the zero-sum space, where Q₀=−I. On span(w,g), H interchanges the two axes up to positive factors: H w=κ g ||w||²_(D^−1), H g=κ w ||g||²_(D^−1). Thus \(((1+2z)I-H)^{-1}w\) equals \([(1+2z)w+H w]/[(1+2z)^2-κ² ||w||²_(D^−1)||g||²_(D^−1)]\). Project onto h+w; the numerator has a nonzero imaginary part for z=iΩ with Ω≠0, since hᵀw=wᵀg=0 and the other coefficient is real. Hence the second-order output changes at every nonzero frequency under this exact perturbative model. The conclusion translates to the usual real sinusoid's 2Ω component with the conventional amplitude conversion.

This construction does not say that any measured nonlinearity proves these hidden states, and ignores unmodeled double-layer, transport and heating effects. It proves an identifiability obstruction for a specified Markov class and identifies a specific extra observable that repairs it in this example. Run python3 check.py and compare replay.txt for exact generator properties, pulse difference and the second-order algebra.
