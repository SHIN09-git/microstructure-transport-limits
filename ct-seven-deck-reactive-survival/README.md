# Exact seven-point microstructures can hide an exponentially small early reaction signal

Research draft, author-side checked. Use the same [67%-solid separated sphere materials](../ct-spherical-seven-deck-67pct/README.md), with identical oriented phase words through seven points, identical particle-radius lists and connected open pores. With a uniform initial tracer, the early survival curves differ at a **nonzero, exactly specified exponential scale**. Thus the difference is invisible to every algebraic order in short time. This holds both for absorbing solid spheres and for a distinct soft-trap model with uniform molecular diffusivity and finite volumetric reaction inside the spheres. It is not a claim about surface-limited Robin chemistry, measured catalyst effectiveness, mean survival or reaction kinetics inferred from a real tomogram.

## Geometry and high-order matching

The varied sphere centers are the eight possible row slots per macrocell in the cited construction. There are 30 transverse y, 6 transverse z and 6 x macrocells; use M=100, so the slots of any one x row are at distances delta=1/600. Their common radius eps=delta/10=1/6000. For each of four roles an occupied detector requires private residue 0, and an occupied carrier requires (residue 0, sign +) or (residue 1, sign −). As in the parent, three independent signs are X=(-1)^i, Y=(-1)^j, Z=(-1)^k; the fourth is D=(-1)^{i+j+k+c}. The private residues are i mod 3, j mod 3, k mod 3 and i mod 5. Group translation samples these private residues and the free signs independently by CRT.

A carrier indicator is A(P)+S B(P) with mean-free B over its private residue P. A term changing c must use an odd number of D carriers, hence also odd signed carriers in each free role after averaging the free signs. A solitary use of a role's private residue then annihilates the average. Consequently at least two factors of each of the four roles are needed. This proves the finite center deck through order seven even for prescribed arbitrary integer displacements on the fine spatial grid, where conditioning on initial slot residue fixes all roles of the translated positions. The same count gives equality for sums over unordered distinct varied point subsets of size at most seven with any translation-invariant score on those subsets. The exact checker verifies equal counts 2592 and the unique macrocell containing all eight seats in c=0, versus none in c=1.

Take common background spheres periodic under the fine catalog grid group exactly as in the parent and out of a clear tube around each row. There is ample room here to place the varied spheres and leave open tubes: for instance tubes of radius 1/200 around the finitely repeated row axes remove less than 2% of the volume; eps=1/6000. Within the remaining part of a fine cell a finite disjoint balls packing of volume exceeding .67 of the whole cell can be produced by filling the open complement with disjoint interior balls up to any prescribed smaller volume, then taking a finite initial segment. Use only interior, strictly separated closed balls, then rescale their radii down continuously to enforce the exact total common solid volume .67 including the common total from the varied balls. The fine-cell period is fixed; there is no limiting claim about the physical size of background particles. The group-periodic background preserves the full continuum phase words through order seven as proved in the parent, and the selected x-axis witness segment has positive clearance from it.

A path touching all eight varied balls in the full row has minimum possible length
\[
 L=7\delta-2\varepsilon=17/1500 .
\]
It must touch the two extremal balls, and a straight row segment realizes this infimum, intersecting each intermediate ball. Any subset of varied balls with centers in different macrocells requires path length at least
\[
 L_{\rm far}=\min(1/30,\,1/6-7\delta)-2\varepsilon=33/1000>L .
\]
These are torus distances, so no alternative through a cell seam has been omitted. The background does not supply new varied holes or shorter distances.

## Inclusion–exclusion isolates the first differing encounter

Let Brownian motion on the unit torus have generator D_0 times the Laplacian, D_0>0, and uniform initial location. For perfect absorption let W_i(t) be the indicator of having touched varied ball i by time t; let W_bg be the indicator of avoiding the whole background until t. For the soft-trap case, fix a finite volumetric kill rate kappa>0 and set W_i(t)=1−exp(−kappa times occupation time in ball i by t); W_bg is exp(−kappa times occupation time in the background). Our normalizations are survival from a uniform torus start, with points initially in perfect absorbers already dead. Dividing the hard survival by the common pore volume gives the equivalent uniform-pore initial convention.

In either case the survival is E[W_bg product_i(1−W_i)]. Expand the **finite** product. Terms summed over subsets of size <=7 match exactly: W_bg is invariant in law under the fine grid group and the score for a collision subset depends only on its relative positions under that group; apply the center deck. Larger subsets spanning macrocells make only exponentially smaller terms, as shown below. The sole surviving single-cell term is the eight-ball witness in specimen A. Its sign is plus, since eight is even. Thus the survival difference isolates an actual eight-encounter probability or correlation, not a difference of two approximated solver outputs.

For short times use the small-time Brownian path large-deviation principle on the torus, with free uniform initial location. Its rate at speed 1/t is (4D_0)^−1 times the energy of an absolutely continuous unit-time path, using a continuous lift. This follows from the Gaussian Wiener path principle (Schilder), adding the uniform starting position and projecting modulo periods. The upper bound for the witness score follows by touching the closed target balls and dropping the background and rate weights: every such path has energy at least L² by Cauchy–Schwarz. The larger, far subsets have energy at least L_far², uniformly over their finitely many subsets.

For the matching lower bound take a row path that penetrates the interior of all eight balls, stays a positive distance from the background and has length arbitrarily close to L. In the hard model an open neighborhood of this path still has all required hits and avoids the background. In the soft model allocate a small fixed positive portion of path time inside each varied ball and use constant speed on the remaining traveling part. In an open uniform neighborhood all eight occupation times are at least c t for some c>0, while background occupation is zero. The product of the eight soft weights is bounded below by a positive constant times t^8 for small t, which does not change the logarithmic rate. Let the allotted stopping time and the endpoint penetrations tend to zero after taking the short-time limit; the path energies approach L². These arguments give
\[
 S_A(t)-S_B(t)>0\quad\text{for sufficiently small }t,\qquad
 \lim_{t\downarrow0}4D_0 t\log\big(S_A(t)-S_B(t)\big)=-L^2 .
\]
The higher-subset remainders are exponentially negligible even after summation, since the geometries are fixed finite sets and L_far>L. Soft coefficients are fixed positive; no uniformity as kappa tends to zero or reaction-model equivalence is asserted.

## Positive-real Laplace consequence

For s>0 put R_i(s)=integral_0^infinity exp(−s t) S_i(t) dt. The same signed difference satisfies
\[
 \lim_{s\to+\infty} s^{-1/2}\log|R_A(s)-R_B(s)|=-L/\sqrt{D_0}.
\]
Indeed the earlier positive small-time difference is between exp(−(L²/(4D_0)+epsilon)/t) and exp(−(L²/(4D_0)−epsilon)/t) for suitably small times. Saddle bounds for st+alpha/t (minimized at t=sqrt(alpha/s)) give the limit after epsilon→0. The integral outside a fixed small neighborhood is O(exp(−s t0)/s), so it cannot cancel this slower, positive contribution. This is a positive-real Laplace estimate, not a claim at imaginary frequency or a noise minimax theorem. In particular the difference has zero coefficients in every short-time algebraic expansion, even though the response functions are different.

The observables are related to classic diffusion-controlled survival among traps (see [Torquato and Yeong](https://doi.org/10.1063/1.473941)); the use of the [Brownian path large-deviation principle](https://research.ibm.com/publications/some-asymptotic-formulas-for-wiener-integrals) is standard. The construction adds an exact low-order matching comparison and a specified shortest eighth encounter, not a claim that those analyses anticipated or failed a measured catalyst.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
