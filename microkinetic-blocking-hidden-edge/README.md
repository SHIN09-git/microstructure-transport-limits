# A reversible blocking interface can hide a missing transition from every mean-current waveform

Author-checked ideal stochastic model, not independently reviewed or measured. Unlike the [marked catalytic nonlinear counterexample](https://github.com/SHIN09-git/microstructure-transport-limits/blob/4b45b7869e0cdb827b486e6c35dafaad699d29fe/microkinetic-higher-order-blindness/README.md), here the electrical readout is the time derivative of a real state charge, with no marked current channel. It represents a reversible blocking/adsorption interface, not a steady faradaic turnover cycle. Two mechanisms have different transition topology and different coverages after finite steps, yet the same mean electrical response for **any** time-dependent drive. Even their equilibrium two- and three-time charge moments agree; a four-time moment separates them. General detailed balance and impedance methods are classical; the explicit pair is the claim here.

## Two reversible transition graphs

Use charge labels q=(0,1,2) and bias u∈[1,2]. Put π_j(u)=exp(j u)/Z(u), D=diag(π), and g=(1,−2,1). Use column generators

    Q₀ = π1ᵀ−I,
    Q₁ = Q₀ + κ g gᵀ D^(-1),    κ=π₀π₁/2.

Both have zero column sums and the same stationary π; Q_i D is symmetric, enforcing bond-level local detailed balance with energetic bias q_j u. For i≠j, (Q₁)_ij=π_i+κ g_i g_j/π_j. This cancels the 0↔1 edge exactly. It leaves the 1↔2 edge positive, since it reduces its corresponding symmetric conductance from π₁π₂ to π₁(π₂−π₀)>0. The 0↔2 edge is strengthened. Thus Q₀ has all three undirected edges, Q₁ is an irreducible path, at every allowed bias. Strictly positive u excludes the degeneracy π₂=π₀. Charge is signed per transition by the change in state charge, so the mean current here is accumulation, not indefinite DC turnover.

Since qᵀg=0, both models obey the same closed equation for the population mean charge:

    d(qᵀX)/dt = qᵀπ(u(t)) − qᵀX.

For any prescribed bounded time-dependent bias, both yield identical mean charge and mean electrical current whenever their initial mean charges match. This is exact at any drive amplitude, not a statement confined to linearization. If initialized at common equilibrium π(v) and stepped to u≠v, their initial difference in state derivatives is
    κ g [Z(u)/Z(v)] [exp(v−u)−1]²,
nonzero in every coordinate. A state-selective occupancy measurement can therefore distinguish the mechanisms, and the mean electrical trace cannot. Full single-site charge trajectories with enough resolution are of course not claimed identical, because the missing jump changes them.

## A four-time equilibrium distinction

At fixed u denote the backward semigroups by P_i(t), acting on observables in L²(π). Reversibility makes them self-adjoint. The reset generator on observables is \(\langle\cdot\rangle_\pi-\mathrm{id}\). The perturbation is κ times the orthogonal rank-one kernel \(f\mapsto(D^{-1}g)(g^\top f)\), with eigenvalue λ=κ gᵀD^(-1)g on h=D^(-1)g. Hence h, orthogonal to 1 and q in L²(π), decays at rate 1−λ>0 in model 1 rather than 1 in model 0. The strict inequality follows from irreducibility and detailed balance. Both P_i act exactly the same on q:
    P_i(t)q = mean_π q + exp(−t)(q−mean_π q).

Their equilibrium two-time charge moments coincide, since the semigroups agree on q. Three-time moments \(\langle q, P_i(s)[q\,P_i(t) q]\rangle_\pi\) also coincide by self-adjointly moving P_i(s) onto q. For four times with consecutive gaps s,t,r>0, the moment is
    \(\langle (P_i(s)q)q,\ P_i(t)[q(P_i(r)q)]\rangle_\pi\).
The first and last factors are the same under both models. Their components along h come from q², with gᵀ q²=2. Thus the difference, model 1 minus model 0, is exactly

    4 exp[−(s+r)] · [exp((−1+λ)t)−exp(−t)] / [gᵀD^(-1)g] > 0.

The same difference holds for fourth joint cumulants because all lower moments at the relevant times agree. This does not say a given instrument can resolve stochastic four-time statistics, or that detecting a fourth cumulant uniquely identifies a missing edge in a broader model. It shows why even combining the entire deterministic electrical response with equilibrium low-order charge noise need not identify a reversible interface.

Run python3 check.py and compare replay.txt. It verifies the exact missing edge, local balance, shared mean dynamics, and the strictly positive fourth-order geometric factor at rational e^u values; this is a synthetic Markov check, not a data analysis.
