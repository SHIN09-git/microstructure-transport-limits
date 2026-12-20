# Softening invisible to every softer uniform fixture

Author self-check. Globally minimizing, uniformly driven antiplane elastic strip without hysteresis or inertia, as in the [exact Maxwell pair](../cohesive-uniform-maxwell-exact-alias/README.md). This is not an assertion that real fracture always follows the global-minimum branch. The classical convex-envelope mechanism is credited; the result compares *different fixture stiffnesses* and says which exact equilibrium observations can never add information.

Let m be the known normal-to-interface shear fixture stiffness G/L, and let C_m(b)=m b²/2+Φ(2b)/2 for trace b and cohesive potential Φ′=T. For uniform imposed g the complete fields reduce to constants b minimizing C_m(b)−mgb, with force m(g−b). Assume Φ continuous and bounded for large |b| (e.g., traction law compactly supported, or analogous coercivity), so all positive-stiffness minima exist. Set M>0, E=C_M^**, the closed lower convex envelope.

**Exact redundancy.** For every strictly softer 0<m<M and every drive g,

    arg min_b [C_m(b)−mgb]
      = arg min_b [E(b)−(M−m)b²/2−mgb].

Thus the complete uniform equilibrium force/displacement fields in every softer fixture are determined by the envelope recoverable at one harder fixture M. This is a conclusion under exact global selection, not a numerical approximation. At M the envelope alone need not identify actual interior contacts of a supporting chord; complete measured load/displacement sets at M may include that distinction.

## Proof

C_m=C_M−(M−m)b²/2. In one dimension, at any b where E(b)<C_M(b), the envelope is the chord between two finite distinct contact points on either side, by coercivity. Equivalently, take a support slope of E at such b: b lies in the convex hull of the compact scalar minimizer set of C_M minus that support line (the subdifferential of its convex conjugate), is not itself a contact minimizer, and hence lies strictly between two minimizers. Subtracting the strictly convex quadratic makes the difference strictly **above** the line interpolating the two endpoint values; an additional linear load does not change this strict interior comparison. Therefore none of these noncontact points can minimize the right-hand objective. At each of its minimizers C_M=E, and C_M≥E everywhere, proving equality of values and exact minimizer sets. The objectives are coercive after subtraction: bounded Φ gives E(b)≥M b²/2−const by a convex quadratic minorant. This argument shows that no unknown interior selection rule at M can affect predictions at a strictly softer fixture.

The data at M include the minimizer trace b for each scalar drive (or recover it from force M(g−b)). The concave minimum-value function, with slope −b with respect to load where differentiable, is determined up to an additive constant. Convex duality recovers E up to that same constant; it cancels in the softer minimizations. This statement assumes a complete continuum of uniform loads, not finite sampled forces.

## One explicit pair invisible below any prescribed stiffness ceiling

For a chosen ceiling M, multiply each cohesive law in the previous exact pair by M. Their C_M are correspondingly the scaled pair with a common envelope and the same **true** minimizer sets at M, including the two threshold endpoints rather than the open interval. The theorem now gives identical actual equilibrium fields for all drives in every m≤M, even a continuum of fixture stiffnesses; the laws still differ, share the same peak and fracture-energy integral, and retain positive descending branches. Hence any finite family of softer uniform fixtures can be collectively uninformative about some part of an otherwise admissible cohesive law, if no bound on the magnitude of negative slope is known. A fixture exceeding such a slope bound can instead remove the Maxwell interval, as shown in the prior work. Nonuniform loading, transient or metastable-state observation is outside this nonuniqueness theorem.

Run `python3 check.py | cmp - replay.txt` for exact secant-gap identities at representative interior fractions. The proof, not the sampled checker, treats all g and all m≤M.
