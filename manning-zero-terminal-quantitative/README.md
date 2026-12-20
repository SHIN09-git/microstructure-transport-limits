# A certified thirteenfold tracer ambiguity in the zero-ended design

Author self-check, not peer review. For the [pure-to-binary zero-ended construction](../manning-zero-terminal-design/README.md) there exist two positive Manning tracer laws with identical exact complete profiles/marker paths and tracer-two ratio >13 at the unique stable marker. The same two laws have alternate-force dissipation ratio >14 there. This is a constructed nonideal convex local Gibbs model using the reference flux/composition of the companion. It is not a numerical evaluation of a published alloy, an experimental effect size, or a claim that a particular CALPHAD assessment permits the two laws.

## A certified finite continuation
Let h∈[0,1/25], t=h², b_i=g_i+z₀, z₀=1/20 and d_i=b_i²−t. The three equations in §3 of the companion become the single nonsingular continuation system at fixed c₀ and q₀:

    f₁ = Σ q_i (z₀ b_i−t)/d_i − κ Q = 0,
    f₂ = Σ q_i g_i/d_i = 0,
    f₃ = c₀·g = 0.

The identical equations apply with q₀ multiplied by the positive factor required by the macroscopic profile. We work with unscaled q₀. Divide t∈[0,1/625] into 960 closed equal slabs, with the listed rational centers x_j and box half-widths (R,R/8,R), R=37/100000. In each box the signs ensure that g_i+z₀±h always have the signs of q_i, so both weights are positive. Let B_j be the exact inverse of ∂_g f at the center and middle t. For T_{j,t}(g)=g−B_j f(g,t), the checker encloses I−B_j∂_g f over the full box and slab by rational interval arithmetic. Row sums in the weighted maximum norm give a strict uniform contraction bound. It separately bounds |B_j f(x_j,t)| by its midpoint value and an interval t-derivative. The sum of the normalized shift, derivative bound, and the larger normalized distance to the adjacent centers is strictly below one in every slab. Thus the contraction maps its own box into itself and in fact its image at a common slab boundary is inside both boxes. Fixed points from adjacent slabs agree by uniqueness. There is a continuous smooth branch from the exact fold (which lies in the first box); at each fixed point the invertibility also follows from the contraction. Seeds guide the verification but carry no floating-point trust; all decisions use rational enclosure of the full slabs.

The compact parameter interval permits a uniform neighborhood in s around s₀: with the same centers and matrices, strict interval inequalities and sign margins persist by continuity for q(s) and c(s), after common positive normalization of q(s) at s₀. More formally all finite real inequalities persist on a common intersection of finitely many open neighborhoods, and adjacency persists there as well. Therefore choose a smooth h(s) with support within that neighborhood and h(s₀)=1/25. Outside that support taper and glue exactly as in the companion. This proves the larger separation without assuming an unproved overlap of local implicit branches or treating numerical seeds as a continuum proof.

## Certified outputs at the marker
At h=1/25, the last box gives

    (D₂*)_small-z / (D₂*)_large-z = (g₂+z₀+h)/(g₂+z₀−h) > 13.

The independent alternate force is f=(c₀₂,−c₀₁,0), so c₀·f=0. Comparing fᵀM(a)f between the two branches via rational intervals on the last box gives >14, in the same ratio orientation. These ratios are unchanged by the common positive flux rescaling used in the companion. The known driving force of the original diffusion couple is *not* the alternate force: on that observed drive, the two responses and dissipation are identical by construction.

## Reproduce
Run python3 check.py; compare its output with replay.txt. The integer centers are inside the script. Python's standard library exact Fraction suffices, with no solver or data download. Generation of the centers is irrelevant to certificate correctness.
