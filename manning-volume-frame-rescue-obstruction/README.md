# A marker-free second read can separate Manning branches, but not always in ternaries

Author self-checked mathematical diagnostic. Uses the [one-couple bifurcation](../manning-single-couple-positive-fold/README.md), with the closure of [Sadhu et al., Acta Materialia (2024) 120000](https://doi.org/10.1016/j.actamat.2024.120000). This note concerns a known composition, known thermodynamic force calibration and known first complete intrinsic flux. It is not a claim about a measured alloy or about actually being able to produce every independent force by intersecting practical diffusion paths.

## Extra read: volume-frame flux only
At a fixed strictly positive composition c with 1ᵀc=1, chemical forces x lie in E={c·x=0}. Let P=I−c1ᵀ map intrinsic fluxes to volume-frame fluxes. Take two positive Manning branches M_a,M_b, with common nonzero intrinsic flux q=M_a g=M_b g for the known first force g∈E and all entries q_i≠0. Assume the common sum Q≠0 and distinct z values (Q=0 is already nonsingular unique with all fluxes nonzero). The inverse formula gives

    M_b⁻¹−M_a⁻¹ = (z_b−z_a) B,
    B = diag(1/q_i)−11ᵀ/Q,   ker B = span{q}.

It follows that the difference of the volume-frame operators on E is

    P(M_b−M_a)|_E = −(z_b−z_a) P M_b B M_a|_E.

Here M_a E is an (n−1)-dimensional subspace containing q, so B M_a|_E has rank n−2; the final projection can lose at most one. Thus the rank of the volume-frame difference is at least n−3 and at most n−2. In n≥4 two distinct branches necessarily differ under some second force. With exactly two candidates, their predicted difference is an explicit finite matrix; a selectable second force outside its kernel and one scalar volume-frame flux component/readout not annihilating that difference suffice. No second intrinsic marker is needed **for this read**, although a sufficiently independent, registered, realizable drive and known local gradients remain necessary. If all q have the same sign, B is semidefinite and definite modulo q (Cauchy–Schwarz with weights q or −q); the projected difference then has rank n−2 even for n=3. For a direct proof use the variational identity
    R_M(j) = min_Q (j+cQ)ᵀM⁻¹(j+cQ),    1ᵀj=0.
If the two minimized inverse quadratics agree on j, semidefiniteness and positivity of the first compare the endpoint minimizer and force the minimizing intrinsic vector into ker B. Hence only j∈span(Pq) can lie in the difference kernel.

## Exact ternary exceptional condition
For n=3 let n_a=M_a⁻¹c and n_b=M_b⁻¹c, both in q⊥ since c·g=0. The image B(M_a E)=B(n_a⊥) is a line. It equals span(n_b) precisely when some solution of B y=n_b belongs to n_a⊥. One such solution is y=diag(q_i)n_b, since q·n_b=0; adding any multiple of q cannot change n_a·y. Thus the entire volume-frame tensors coincide precisely when

    Σ_i q_i (n_a)_i (n_b)_i = 0.

In flux/force/root data this is equivalent to

    C(c) = Σ_i c_i²(g_i+z_a)(g_i+z_b)/q_i − z_a z_b/Q = 0.

The last identity uses c·g=0 and Σc_i=1. Except on this locus, any additional force not collinear with g distinguishes the full predicted volume-frame flux (as the difference map then has rank one).

## A positive counterexample to using even the full volume-frame tensor
Use the exact positive pair of the companion: g=(1,−1/100,−1), q=(1,66190/705551,−1919/14399), z_a=1/10, z_b=1/50. Let c₂=u, c₁=(1−u+u/100)/2, c₃=(1−u−u/100)/2; Gibbs–Duhem is exact. The quadratic C(c(u)) is

    −8823647547 u²/6288050000 + 2647359 u/950000 − 805412179/585295000.

It changes sign between .920 and .921, and c remains strictly positive there. Thus at its interior algebraic root u*, the two distinct mobility weights (second component ratio 9) give both the exact same first intrinsic flux and the exact same *complete* volume-frame tensor at that composition for all admissible drives. The full intrinsic operators remain different and a second intrinsic read can distinguish them. If the first couple happens to realize this state/force, no collection of additional *volume-only* crossing data at that one composition breaks this particular ambiguity. This does not mean volume-only data at different compositions are always useless, nor that a physical thermodynamic model is known whose measured crossing coincides with the example.

## Reproduce
Run python3 check.py. It checks the force-simplex compatibility, exact two positive roots, the polynomial at rational points and a strict rational bracket for its interior zero. The rank and exceptional locus are established analytically.
