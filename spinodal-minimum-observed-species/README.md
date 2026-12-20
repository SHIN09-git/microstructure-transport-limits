# Sharp species-channel counts for linearized multicomponent phase-field identification

Research draft, author checked; not independently reviewed or experimentally validated.

The [one-channel pencils](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8e099afd5a49e1df3185456192af12d4127e4f8c/spinodal-partial-channel-limit) exhibit an indirect distinction between known and unknown mobility. This note gives **sharp worst-case counts of simultaneously observed, independently calibrated composition channels** when any number of wavelength and time snapshots is permitted and all independent input perturbations can be prepared. It uses the same closed multicomponent linear response model as the [full-matrix inverse](https://github.com/SHIN09-git/microstructure-transport-limits/tree/d541b8041cc07bf3bc09049df094297fec4bed4e/spinodal-multicomponent-linear-inverse), not uncalibrated intensity images or real specimen trajectories.

## Counts

For d≥2 independent composition degrees of freedom, assume the two physical pencil coefficients are irreducible after their common symmetrization. Full response means complete signed linear temporal observations for each selected wavelength and every input.
- If the mobility **metric** is known (up to an irrelevant spatially fixed scalar for this pointwise matrix solve), the sharp worst-case number of output channels is max(1,d−2).
- If the mobility metric is **unknown**, the sharp number is d−1.
- Sufficiency recovers the complete response matrices; applying the thermodynamic rank assumptions and global scale calibration from the full-matrix result then recovers the actual constitutive matrices as stated there. A missing global energy scale or rank-deficient bulk Hessian is a separate issue.

The lower examples have constant coefficients on the composition domain, SPD thermodynamic Hessians, and irreducible physical pencil pairs. They therefore remain aliases when observed at multiple compositions under these same linear-response hypotheses. The assertions concern exact rank, not a robust wavelength design in an apparatus. They allow measuring any r independent linear species channels chosen in advance: by rotating fixed composition perturbation coordinates the examples align with a specified r-channel row space.

## Why the counts suffice

When mobility is known, whiten using its inverse square root so the pencil coefficients are symmetric. Let W_z be the joint accessible span from all output vectors under all powers of the pencil at wavelength parameter z; let W span these subspaces over all z. If r≥d−2 and W were proper, its dimension would be r or r+1. If it is r, all observations stay in the same measured subspace for every z and this is common invariant. If it is r+1, there is an open interval in z with W_z=W: one reachable vector outside the fixed r-dimensional measured space remains outside it locally. Then W is invariant under an interval of pencils and hence both coefficient matrices, contradicting irreducibility. Thus collective span is full. The [cross-wavelength symmetric bilinear identity](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8e099afd5a49e1df3185456192af12d4127e4f8c/spinodal-partial-channel-limit) gives exact pencil recovery from this span (with d+1 distinct wavelengths sufficient by polynomial interpolation).

If mobility is unknown but r=d−1, the unmeasured kernel line W₀ would have to be invariant under the pencil at any blind wavelength. It is not invariant under both coefficients by irreducibility; the projection of its image onto measured coordinates is an affine vector function of z, so it vanishes at at most one z. At every other z the initial measured rows plus one generator-multiplied row span the full d-dimensional space and the standard shifted-row solve recovers that generator. Three distinct wavelengths therefore yield at least two complete generators and hence both matrices. This argument does not use a known whitening.

## Lower count with known mobility

For d≥4 put r=d−3 measured coordinates O and three hidden coordinates a,b,c. Use the fixed known mobility I. In the four-dimensional sector consisting of the first measured vector e and a,b,c use the [symmetric hidden-state example](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8e099afd5a49e1df3185456192af12d4127e4f8c/spinodal-partial-channel-limit): A has diagonal (4,3,3,7) and edges e-a,b-c of weight +1; B has diagonal (5,4,4,b₀) and edges e-b and a-c of weights +1 and −1. Append the remaining r−1 states with distinct A diagonal values outside the four base eigenvalues, and attach each to e by a small nonzero symmetric B edge, with sufficiently positive B diagonals. At every z the entire reachable output space is contained in O plus span(a+zb), invariant under the pencil; hence changing b₀ does not affect any observations. The base A eigenvalues are simple, the B graph in that eigenbasis connects both original two-dimensional blocks, and each appended state is connected by its B edge to e. This makes the enlarged pair irreducible. Thus r=d−3 can fail even with all wavelengths, and any smaller observation count can fail by observing a subset. At d=3 the trivial unobserved count zero cannot work, and the previous criterion proves one is enough.

## Lower count with unknown mobility, any r=d−2≥1

The r=1 case is the [explicit 3×3 unknown-mobility alias](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8e099afd5a49e1df3185456192af12d4127e4f8c/spinodal-partial-channel-limit). The extension below ensures genuinely irreducible higher-dimensional aliases, not a direct sum that would violate the hypotheses.

For r≥2 index measured coordinates by (e,e₂,…,e_r), hidden coordinates by (a,b). Pick distinct numbers d_j∈(1/3,1/2) for j≥2 and a small t>0. Put
```
η_j=t/d_j,  β_j=t sqrt(η_j/(r−1)),  ζ=t²,
R=diag(1,1+η₂,…,1+η_r),   γ=1+ζ.
```
Let Q be the r×2 matrix whose first column is t e and whose second column is β=(0,β₂,…,β_r). Set
```
G=[[R,Q],[Qᵀ,γ I₂]],   g_z=(1,z),  v_z=(0_O,−z,1).
L_z=[[P_z,e g_zᵀ],[g_z eᵀ,(3+4z) I₂]] = A+zB .
```
Here P_z has common diagonal offset (3+4z); its first diagonal increment is −t, remaining increments d_j, and off-diagonal entries (1,j)=(j,1)=−z β_j/η_j. Other off-diagonal entries are zero. Baseline mobility is I. For small t, A,B are SPD: their limiting leading blocks have positive diagonals with only one coupling of size 1 in each, and the added observed B edges are O(sqrt t). G is SPD and differs from I by O(t). The observed span O plus span(g_z in the hidden plane) is invariant for L_z, and v_z is an orthogonal eigenvector in the hidden plane.

Define p=(p_O,0,−t) with p_O=(0,d₂β₂,…,d_rβ_r), and w=G⁻¹p. Since Σ β_j²/η_j=ζ, exact block multiplication gives
```
L_z G − G L_z = p v_zᵀ − v_z pᵀ.
```
Use instead the pencil L'_z=L_z+v_z wᵀ (still affine in z) and mobility M'=G. Then L'_z G=G L'_zᵀ; its two coefficient matrices symmetrize with G⁻¹ and remain SPD for small t because the modification is O(t). The change maps into the baseline blind eigenline, so it changes none of the measured row powers and no signed scalar or multichannel linear histories for any wavelength. The two different models are not a global scale since one mobility is I and the other is G.

**Irreducibility check.** As t→0 the baseline A and whitened A' both approach a simple matrix: e and a form a two-dimensional block of eigenvalues 2,4, b has 3, and e_j has 3+d_j. For fixed d_j all spectral gaps stay positive. Their eigenvectors differ from these limiting ones by O(t) (simple, uniformly separated real-symmetric eigenpairs after whitening). In that eigenbasis B and whitened B' have size-order-one couplings from b to both e±a directions, plus couplings of size exactly order sqrt t from each e_j to both e±a directions before O(t) corrections. No such edge vanishes for small t. The graph is connected, hence no subset of simple A eigenspaces is common invariant. This proves the construction has not evaded the hypothesis by appending a decoupled unobserved species.

Run `python3 check.py | cmp - replay.txt` with SymPy for an exact sample of the block identity, row cancellation and distinct limiting eigenvalues. The proof establishes general t and r; the calculator is not a simulated specimen. The lower and upper counts concern known exact linear responses of a specified scalar-gradient phase-field system, not nonlinear preparations, experimental image noise or journal tier.
