# Low-porosity isotropic Stokes flow through fixed thin-tube networks

Research note, author self-check, not peer reviewed. We obtain a stricter explicit low-porosity isotropic coefficient for a **fixed finite round-pipe network** in a cubic periodic cell. The reduction to Poiseuille–Kirchhoff graph flow is classical thin-network analysis; see, e.g., [Panasenko and Pileckas](https://doi.org/10.1016/j.jmaa.2020.124335). The pore-class question and numerical periodic shape optimization are related to [Guest–Prévost](https://doi.org/10.1016/j.cma.2006.08.006). Our point is a cycle/volume inequality for the normalized isotropic graph and an exactly solved minimal primitive-cycle subclass. It is not a solution of the unrestricted small-porosity optimum or a manufacturing test.

## 1. Fixed network class and the coefficient

Use a cubic unit 3-torus and a fixed embedded periodic finite graph with straight edges of positive lengths ℓ_e. Edges may wrap but only meet at designated vertices with distinct ends near them. Each edge is given a circular pore cross-section ε² A_e, A_e>0 fixed, and is joined at vertices through Lipschitz fluid connectors with matched collars, of diameter O(ε) and fixed uniformly controlled rescaled geometry. Solid walls impose no slip. Let V=Σℓ_e A_e; the pore volume is φ_ε=ε² V+O(ε³). The controlled junction assumption allows multiple ports and disconnected networks; it rules out new length scales or pinch-offs at each ε.

The leading geometry is the graph with conductances c_e=A_e²/(8πℓ_e). The mean vector transported by an edge circulation F is M(F)=Σ b_e F_e where b_e is the edge displacement in a compatible lift, with |b_e|=ℓ_e. Let K_g be the response with quadratic dissipation Σ F_e²/c_e and exact Kirchhoff conservation. Then ε⁻⁴K_ε→K_g. If K_g=k_g I, then
```
k_g ≤ V²/(8π·3^(3/2)).
```
Thus the isotropic leading coefficient k_ε/φ_ε² is ≤1/(8π·3^(3/2)) in this class, rather than the axis-only value 1/(8π). Three separate equal-volume straight pipes give 1/(72π). We do not settle the coefficient between these two values for general branched networks. In the **bouquet** subclass with only loop edges at each node (or disjoint loops), the three straight pipes attain the exact isotropic maximum 1/(72π). The same optimum holds for a graph with exactly three independent integer cycles whose winding map is a lattice isomorphism, even with arbitrary junctions (§5). The graph is held fixed in the ε limit; no estimate is uniform over a growing number of edges, shrinking graph embedding separations, or uncontrolled junctions.

## 2. Why the Stokes coefficient is the graph value

In each long cylindrical tube the axial flux is constant by incompressibility. Use Poiseuille's sharp cross-section scalar dissipation bound at fixed flux; integrated over its length ℓ_e−O(ε) it costs at least ε⁻⁴(ℓ_e−O(ε)) 8πF_e²/A_e². At each connector the fluxes satisfy Kirchhoff. The macroscopic mean of any fluid field is exactly M(F): on each edge strip and each vertex patch take an affine primitive of a constant load in that local lift. When integrating by parts, internal traces cancel except for the constant lift jumps at the cuts, each multiplying the signed flux. These deck jumps produce M(F); choosing different vertex representatives changes the sum by vertex offsets paired with Kirchhoff and hence by zero. This is a topological identity for the mean functional, not a thinness approximation. It supplies the leading upper bound on K_ε.

For the matching comparison use the axial Poiseuille profile of flux F_e in each long tube, and join those profiles through the rescaled connector. Their prescribed signed collar fluxes balance. In the fixed rescaled Lipschitz connector a solenoidal H¹ extension with zero wall trace and these collar traces exists: start with cutoff collar profiles and correct their mean-zero divergence by a standard bounded right inverse (Bogovskiĭ). Its Dirichlet energy is bounded by a fixed constant times the sum of squared collar fluxes in the rescaled problem. Rescaling back with physical flux F_e gives O(ε⁻³ ΣF_e²) energy in all connectors, lower order than ε⁻⁴. Exact flux and mean are unchanged. Finite dimensional maximization of flux work minus dissipation then gives ε⁻⁴K_ε→K_g. The argument does not use a pressure expansion in possibly rough junction coordinates.

## 3. Integer winding gives an isotropic graph bound

For coordinate forcing e_i, let F^(i) be the optimal graph circulation. Its sign-oriented directed edge support decomposes into positive weighted directed cycles. Every such cycle has strictly positive integer drive along e_i: the electrical edge drops are F_e/c_e after orienting with the flow, and summing along a directed cycle cancels the vertex potentials and leaves the coordinate winding. Thus its winding component is at least one. If K_g=k_g I, the mean i-flux is k_g, so the total weight of a cycle decomposition is at most k_g. In particular |F_e^(i)|≤k_g on every edge, even if that edge participates in many cycles.

Let u_e∈R³ collect these three coordinate responses divided by k_g (the zero case is immediate). Then
```
|u_e|≤√3,      Σ b_e·u_e = 3,      Σ ℓ_e |u_e|²/A_e² = 3/(8π k_g).
```
The second equality uses true isotropy; the third is the optimal quadratic energy/work identity at each of the three loads. The length/displacement bound and the edge vector cap imply
```
Σ ℓ_e |u_e|^(2/3) ≥ 3^(−1/6) Σ ℓ_e |u_e| ≥ 3^(5/6).
```
Hölder bounds its cube above by (Σ ℓ_e |u_e|²/A_e²)(Σ ℓ_e A_e)². Comparing these two values gives the claimed 1/(8π·3^(3/2)) coefficient. The integer step would not follow for arbitrary irrational loading coordinates; using the three periodic lattice axes when the response is isotropic is deliberate.

## 4. Exactly solvable subclass and a branched contrast

For a bouquet graph all electrical vertex corrections vanish on self loops. Its permeability is a sum of rank-one matrices c_e b_e b_eᵀ with b_e the integer loop winding. The nuclear norm triangle inequality gives
```
tr √K_g ≤ Σ √c_e |b_e| ≤ V/√(8π).
```
Indeed a nonzero integer b_e has 1≤|b_e|≤ℓ_e; contractible loops add no term. For isotropic K_g this is the upper coefficient 1/(72π), attained with the three unit coordinate loops using equal volume.

For a finite branched test in the xy-plane, meet four ports on a diamond at (±b,0),(0,±b), and keep the two axis-winding outer channels of length 1−2b. There are four inner edges of length √2 b. For x loading with total x flux one, horizontal outer current is one, vertical outer current is zero by reflection, and the two equal ring paths carry one-half each; exchange x and y for the other response. The two-component edge flux magnitudes are thus 1 for outer edges and 1/√2 for ring edges. Optimizing areas under the xy volume constraint gives via equality in Hölder the cost function
```
S(b)=2(1−2b)+4√2 b·2^(−1/3) > 2   (b>0),
k_xy = V_xy²/(4π S(b)³).
```
Putting a separate z-pipe and allocating its volume to equalize its response yields k_g=V²/[8π(1+S(b)^(3/2)/√2)²], strictly below the three straight pipes for this particular diamond family. This illustration does not rule out a better branched network.

## 5. Three primitive cycles do not gain from branching (even beyond bouquets)

Suppose the entire graph's integer cycle lattice has rank three and the winding map from it to Z³ is an isomorphism. This includes collections of separate unit primitive axis loops and many connected branched networks. If K_g=k_g I with k_g>0, each coordinate's normalized flux F^(i)/k_g is an integer circulation: the winding vector is e_i, and its preimage in the real cycle space is unique and integral. The directed, sign-consistent circulation decomposition can use integral weights. Every component cycle has positive integral i-winding, so the normalized flux must be exactly one oriented simple cycle with weight one. Denote them C_i. Their cross dissipation is zero for different i because the graph response is isotropic.

We claim these three cycles cannot share edges. If two shared some edges, zero cross dissipation would require both relative orientations among the shared edges, since all resistances are positive. On a connected common path the relative orientation cannot reverse. These two cycles therefore have at least two distinct components of intersection carrying edges. If the intersection has c components, their union has cycle rank 1+c, counting ranks by addition on a graph (the intersection has no cycles since the original cycles are distinct). Hence c=2 and the union already has all three global cycles; no edge outside this union can belong to an independent cycle. After suppressing degree-two paths in the union it is a K4: designate the first cycle A→B→C→D→A, with shared paths AB and CD; the second has the same progression along AB, then B→D→C→A, the opposite progression along CD. The four remaining connectors in the two cycles are BC, DA, BD and CA. A third simple cycle must be a triangle or the remaining Hamiltonian cycle in this reduced graph. Any triangle shares two consecutive edges with the first Hamiltonian cycle, and no opposite path, so it cannot have zero cross dissipation. If the third is the other Hamiltonian cycle, the three reduced cycles all have even edge parity; their integer span omits every triangle (parity is a homomorphism on the integer cycle lattice). But their windings e_i would force them to generate the entire cycle lattice by the given isomorphism. This contradiction proves the claim.

For each of the three edge-disjoint cycles its length L_i is at least one, and with allocated volume V_i its unit-flux resistance is at least 8π L_i³/V_i² by Hölder. Hence V_i≥√(8π k_g), disjointness gives V≥3√(8π k_g), and the exact isotropic coefficient in the stated subclass is 1/(72π). This does not exclude a better network with an additional independent cycle (including a winding-neutral circulation) or a nonprimitive winding sublattice. The obstruction is genuinely topological, not a junction-loss approximation.

## 6. The exact two-node, four-edge optimum

Four edges between two vertices have cycle rank three. Take the lift displacements at the centered embedding to be the four vectors (±1,±1,±1)/2 with an even number of negative signs. The tetrahedral winding lattice has index two, outside §5. If all four conductances are c, the centered weighted covariance of these displacement vectors is K_g=c I with edge length ℓ=√3/2 and V=4ℓ√(8πcℓ). Hence its normalized coefficient is 8π k_g/V²=1/(6√3)<1/9.

The centered equal-conductance version is already optimal among translations of this regular lattice tetrahedron and positive isotropic area choices. For a two-vertex graph, minimizing the single vector vertex correction gives K_g as total conductance times the weighted covariance of its four displacements; adding a common vector to all displacements does not alter this covariance. With weights normalized to sum one, each covariance diagonal is 1/4−μ_i², where μ is the weighted center in the displayed regular embedding. Off-diagonal zero gives μ_1 μ_2=μ_3/2 and cyclic permutations, because the product of the three signs is positive. Isotropy therefore forces either μ=0 or |μ_i|=1/2 for all i, the latter yielding zero covariance. The positive case has equal conductances. Minimizing V at those conductances reduces to minimizing Σ|b+z_i|^(3/2) over translations b; strict convexity and regular tetrahedral symmetry place the minimizer at b=0.

More generally a two-node four-edge graph with positive scalar covariance λ I after normalizing weights w_i has centered lift vectors x_i satisfying x_i·x_j=−λ for i≠j and |x_i|²=λ(1/w_i−1). This follows because the 3-by-4 matrix of columns √(w_i/λ)x_i has orthonormal rows and kernel spanned by the unit vector (√w_i). Thus its Gram matrix is I−(√w)(√w)ᵀ. Set r_i=λ/w_i. The squared lattice differences are r_i+r_j, and the dot product of two difference vectors based at the same vertex i, with different other endpoints, is r_i. Since those differences are integral winding vectors, all r_i are positive integers. In particular there are no unit lattice edges in such positive isotropic tetrahedra. This also solves the full two-node four-edge optimization. The lifted lattice tetrahedron is isometric to the four vectors v_i=√r_i e_i in their three-dimensional affine hyperplane of R⁴, since pairwise squared distances agree. An optimizing common translation can be represented by locating the origin point x in their convex hull (metric projection onto the hull never increases these distances). Write its barycentric weights t_i≥0, Σt_i=1. Then
```
ℓ_i² = r_i(1−t_i)² + Σ_(j≠i) r_j t_j²
     ≥ (r_i+1/3)(1−t_i)²
```
by r_j≥1 and Jensen on the other three t_j. Total conductance times λ is k_g, and the volume identity is V=√(8π k_g) Σ ℓ_i^(3/2)/√r_i. Because (r+1/3)^(3/4)/√r is increasing for r≥1, summing and using Jensen again gives
```
Σ ℓ_i^(3/2)/√r_i ≥ (4/3)^(3/4)·4(3/4)^(3/2) = 4(3/4)^(3/4).
```
Squaring the denominator yields exactly 8π k_g/V² ≤1/(6√3), attained by the centered regular lattice tetrahedron above. Thus **no** two-node four-edge isotropic network improves on three independent straight pipes, despite allowing nonprimitive winding lattices. This conclusion concerns this exact small graph class, not all nonprimitive three-cycle graphs.

Run `python3 check.py | cmp - replay.txt` for the elementary constants and geometry-family replay. No numerically searched optimizer or experimental permeability appears here.
