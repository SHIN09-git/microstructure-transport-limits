# The finite matched-cut M3 pair can also have ambient-identical actual topology

Research draft, not peer reviewed. Applies the nested, boundary-fixed templates of [the topological three-point construction](topological-three-point.md) to the previous independent [256³ M3 pair](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/combined-cubic/README.md). The earlier conductivity bounds, discrete minimum cuts and exact statistic witnesses are inputs, not newly recomputed field problems. The new ingredient is that the **actual subvoxel phase partitions** can be ambient-homeomorphic without losing the finite bound and statistics.

## Statement

At the fixed normalized coefficients 1 and \(10^{-6}\) there exist two periodic materials of nominal side \(256\) with these simultaneous properties:

1. Each high phase has exactly \(1/2\) of the volume; both high and low phase interiors are single connected components supporting all three coordinate windings. There is an ambient periodic homeomorphism matching both actual phase regions and preserving all three period winding classes.
2. Sampling center labels recovers the original M3 pair exactly. Therefore the original matched minimum winding **face-edge cardinalities in the nominal center-sampled voxel graphs** are identical: 5 in the high phase and 17,455 in the low phase, each along each axis. No equality of a physical minimal cut area or of another subvoxel network's cut is declared.
3. For all real-offset full binary word laws, \(D_6=\alpha(9/1048576)\) and \(D_8=\alpha(3/262144)\) for the same fixed \(\alpha\in(0,1]\) determined by the common pair of templates. These are their maximum distances, not estimates of individual selected correlations. The eight-point bound is thus at most \(0.0011444092\%\) in total variation.
4. The directional continuum conductivity ratio is strictly above **54.83 in every direction**, despite the entire actual phase topology agreeing. The rewrite need not preserve cubic shape symmetry. The ratio statement holds by the same one-sided bounds in every unit direction, not by assuming the rewritten tensors remain scalar.

The explicitly sufficient normalized inset parameter is \(h=10^{-23}\) per unit voxel. The corresponding phase partition has extremely thin geometry close to nominal voxel boundaries. This is not a fabrication tolerance claim, a fixed-width guarantee, a conductivity measurement or a claim of equal metric neck areas. It does not claim the eight-point tables themselves are identical: \(\alpha>0\) and equality in their positive distance remains.

## Identical actual topology and unchanged digital readout

Translate the nominal center grid by a common half-unit vector if needed so each voxel is an integer translate of \([0,1]^3\). In every voxel put the reference high chamber \(u_1+u_2+u_3<3/2\) and its complement. Opposite reference chambers meet their same phase through triangular patches on each shared face, making both connected periodic phase interiors with all three windings. Use the two nested high sets \(H_0\subset H_1\) from the prior note; each is the image of the same reference chamber under a cube homeomorphism fixing every boundary point. Both include their correct nominal phase throughout the common inset cube (high for \(H_1\) and low for \(H_0\)). Their high volumes sum to one. The rewrite of a mask uses the corresponding template for its center label, thus glues periodic ambient homeomorphisms from the common reference to both rewritten materials. The regime parameter \(h\) is positive and small, not zero. Every voxel center lies in the correctly colored inset, so counts, exact digital graph labels and all graph certificates of the nominal pair are unaffected. Exact global half volume follows from the exactly balanced original count. This argument does not require the two original voxel partitions to be homeomorphic.

## Exact word-distance reduction

Let \(U=H_1\setminus H_0\) be the active subset of fractional coordinates and \(\alpha=|U|\). Off \(U\) the output is determined independent of the nominal label, on \(U\) it equals that label. Positivity follows because \(U\) contains the common inset cube. A uniform origin's fractional position and integer voxel index are independent; after any fixed real offset the same is true. In a synchronous-origin coupling of the two rewritten masks, a sample can differ only if the fractional position lies in \(U\) and the nominal label differs, of respective probabilities \(\alpha,24/256^3\). The union bound yields \(D_k^{\rm new}\le\alpha\,24k/256^3\). For an integer-offset tuple every fractional position in the word is the same. Conditional on its being in \(U\), the entire word has exactly the old law, and conditional on the complement its word law is the same in both materials. Thus the difference of the two word measures for this tuple is **exactly** the old signed difference multiplied by \(\alpha\). The old integer witnesses attain \(24k/256^3\) at \(k=6,8\), so the bound is attained. This also clarifies why there is no mixing error due to the extra geometry.

## Verified finite ratio transfers with room to spare

The baseline [variational theory and rational bounds](../transport/THEORY.md) gives, for all unit \(e\) at the specified contrast (cubic symmetry),
\[
 k_A(e)\ge a=\frac{1008679151}{174421505738},\qquad
 k_B(e)\le b=\frac{29159480330933588459687023}{276495182300651833655296000000}.
\]
The rewrite changes at most the boundary shell of volume fraction \(6h\). At fixed contrast its full tensor converges to the old tensor by the primal/dual continuity argument of [the previous note](topological-three-point.md). Here a more concrete choice is available by using the **inherited bounded trial fields** directly. Their previous primal and dual admissibility depends only on the imposed mean or divergence and period, not on the coefficient being evaluated. The explicit estimates below give one-sided directional guarantees, not an error certificate for the entire true tensor in operator norm.

For A, use its four disjoint square cone fluxes. With half-width \(w\ge1/2\), \(|w'|\le1\) and transverse coordinates of magnitude at most \(w\), its local vector \(q=(1,w'Y/w,w'Z/w)/(4w^2)\) satisfies \(|q|\le\sqrt3\). The disjoint sum is scaled by \(L^2/4=16384\), so its norm is less than \(2^{15}\). Mixing with the uniform vector in the inherited reciprocal-energy inequality keeps this bound: the optimizer is a convex mixture since the two self energies \(H,C_0\) exceed their cross term 1. For B, its inherited electric trial is \(E=L\nabla[\tfrac12\mathrm{clip}(t/s,-1,1)]\); the half-width is at least \(1/2\), and its almost-everywhere transverse slope is at most 5 (since \((D-d)/(U-u)=80/16\) for this mask). Consequently \(|E|\le256\sqrt{26}<2^{11}\). Mixing with the uniform field also keeps this bound, since its two quadratic coefficients \(C_0,\beta_*\) exceed the cross term \(p=1+5(c-1)/L^2\): for \(\beta_*\) the high contribution \(5(c-1)/(2DL)\) alone exceeds \(p\). This is the same certified rational upper energy even when \(\beta_*\) was rounded upwards before optimizing.

To get uniform directions, rotate either old axial field to each coordinate axis using the appropriate baseline mask symmetry and project onto the reflection parity of that coordinate. Explicitly, for the raw i-axis field \(V_i\), use the average of \(R_{ii}R V_i(R^{-1}x)\) over diagonal sign reflections \(R\). This preserves the mean \(e_i\) and admissibility, does not increase the corresponding original quadratic energy, and retains the sup-norm bound. Distinct axes now have zero energy cross term in their original coefficient inner product, by a reflection flipping one but not the other. Summing the parity-adjusted fields with coefficients \(e_i\) for any unit \(e\), the old diagonal energy bounds persist, and the directional sup bounds are at most \(2^{16}\) for A's current and \(2^{12}\) for B's electric field. Reflection averaging is used on **old** fields in the **old** symmetric coefficient, not to impose symmetry on the rewrite.

At the explicit inset parameter \(h=10^{-23}\) put
\[
 q_A=6h\,10^6\,2^{32},\qquad q_B=6h\,2^{24}.
\]
The old directional divergence-free field in A still has mean \(e\); its inverse-coefficient quadratic energy increases by at most \(q_A\). Thus the new lower bound is \(1/(1/a+q_A)\), by the current variational inequality in the continuum. The new B upper bound is \(b+q_B\) by the unchanged curl-free trial. Both changes to these **one-sided bound endpoints** are less than \(10^{-10}\), since \(a-1/(1/a+q_A)\le a^2q_A<10^{-10}\) and \(q_B<10^{-10}\). Therefore for every unit \(e\)
\[
  \frac{k_A^{\rm new}(e)}{k_B^{\rm new}(e)}
  \ge \frac{1/(1/a+q_A)}{b+q_B}
  \ge \frac{a-10^{-10}}{b+10^{-10}}
  > \frac{5483}{100}.
\]
The last comparison is exact rational arithmetic and is reproduced below. In particular if a realizable all-eight-point report is taken from rewritten A with tolerance \(\alpha(3/262144)\), the corresponding rewritten B is feasible despite identical topology, exact volume and matched digital cuts. Any deterministic positive point prediction has worst-case multiplicative factor \(>\sqrt{54.83}>7.40\). This does not assert a bound for different measurements, e.g. a registered probe that can resolve individual apertures.

Run `python3 -B topological_m3_check.py`. It checks the inherited convex mixture inequalities, the explicit shell-energy budget and rational endpoint margin, and verifies the exact effect of a nested polarity rewrite by symbolic weights, not by re-solving the original PDE or digitally checking the new thin links. Reproduce the baseline separately using [the original evidence ledger](../transport/REPRODUCE.md).
