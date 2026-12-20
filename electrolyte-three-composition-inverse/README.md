# Centering matters: exact ambiguity and an optimal three-composition design for a binary-electrolyte model

Author-checked theory draft; not peer reviewed or run on experimental data.

[Shifting-reference concentration cells](https://www.sciencedirect.com/science/article/pii/S0013468620310811) document the importance of reference composition and distinguish the measured thermodynamic–transference product from its factors. [Operando Raman comparison of salt profiles](https://iopscience.iop.org/article/10.1149/1945-7111/acf626) explicitly uses concentration-dependent transport characterization. [Electrochemical versus electrophoretic estimates](https://iopscience.iop.org/article/10.1149/1945-7111/adca04) combine additional experiments. We study a different question: with a symmetric concentration-polarization cell retaining one chosen mean per run, what do perfect concentration and corrected cell-voltage readouts fundamentally miss, and what choice of a few means produces a quantitatively stable inverse? The scalar polarized model below is a special case, not a replacement for concentrated-solution theory or a statement that those experiments omitted required controls.

## Cell idealization and the data it produces

Fix known constant restricted diffusivity D>0 and known constant effective anion blocking factor q≠0, incorporating the transference and conversion constants. On a fixed symmetric slab [−L/2,L/2], with uniform initial mean concentration m, the one-dimensional concentration obeys
```
c_t=D c_xx,    D c_x(−L/2,t)=D c_x(L/2,t)=q J(t).
```
J is the known current control; signs are internally defined by the oriented x-axis. The corrected bulk potential drop in the same orientation has form
```
V(t)=J(t)∫ ρ(c(x,t)) dx + ∫ W(c(x,t)) c_x(x,t) dx,
```
where ρ=1/κ>0 and W is the reversible concentration coefficient, proportional to the thermodynamic factor times the known nonzero transference factor divided by c, up to constants and sign convention. Electrode, double-layer, polymer volume-change, solvent convection, and separator corrections are outside this special model; assume true bulk voltage can be isolated. Treat ρ and W as functions with independent finite Lipschitz bounds and uniformly positive baselines (choose signs so the admissible W is positive; a negative convention just changes sign). All concentrations used lie in a compact positive interval; no inference outside it.

Indeed the heat equation and equal boundary gradients preserve c(x,t)+c(−x,t)=2m. Any perturbation of ρ or W odd about m is invisible to **all** current histories, corrected bulk voltages and the entire concentration movie in that cell. For ρ the spatial integral cancels by pairs. For W use the primitive between the two endpoint concentrations, which are symmetric irrespective of monotonicity of the profile. These statements concern bulk model traces under this symmetry; spatially resolved electrolyte potential or independently measuring a thermodynamic quantity is a different experiment.

Conversely, in a steady constant-current run choose endpoint concentrations m±u with 0≤u≤R. The steady profile is affine and J=2Du/(qL). In an ideal immediate current interruption the concentration is still this profile, while the ohmic term switches off. The post-interrupt voltage is ∫_(m−u)^(m+u) W. The pre/post difference is (D/q) ∫_(m−u)^(m+u) ρ, with continuous extension at u=0; this does **not** divide small noisy voltage by u. Thus a dense run range measures the symmetric primitive differences for either function g:
```
J_m(u) = G(m+u)−G(m−u),   u∈[0,R],    G'=g.
```
At one mean differentiation in u determines precisely the even part of g about m. The no-go is exact within this forward class even if no voltage noise or concentration error is present.

## Three known means

Translate concentrations by m₀. Choose m₁−m₀=a/2 and m₂−m₀=b/2 with a>0, b/a=α=(sqrt(5)−1)/2, and take R>3a with m₀−R>0. For each mean observe the entire family of symmetric primitive differences with uniform absolute error ε, measured in the fixed corrected voltage units (D/q is a fixed rescaling). Then on the core I=[m₀−R+3a,m₀+R−3a]:
1. noiseless measurements determine ρ and W exactly;
2. for the fixed positive Lipschitz class with a nonzero allowed perturbation, their worst uniform error on I has exact order ε^(1/3) as ε→0.

Both claims also hold if only g is unknown and the other coefficient is supplied. The explicit golden ratio provides a design with controlled rational approximations; the outcome is not a prescription to achieve a particular laboratory precision.

**Upper bound.** For two admissible functions consistent with the same readouts, write G for the primitive of their difference. Each of the three accessible reflections changes G by at most 2ε. Composing the reflection at 0 with that at a/2 or b/2 changes G by at most 4ε under translations a or b when both reflected points stay in their data windows. In particular these moves and their inverses are legal along paths in [x−a,x+a+b] for every x in the core. To check: points encountered on this path lie in [−R+2a,R−a]; reflecting s through 0 puts it within [−R+a,R−2a] and hence within distance R of either of the other centers. Inverses use the same admissible reflections reversed, with the endpoint as the forward starting point.

Starting at x, repeatedly add b and subtract a whenever needed to keep the offsets in [0,a]; there are at most 2q steps for q additions. At convergent denominators q for which qα−p>0, the final offset h=a(qα−p) satisfies c a/q≤h≤C a/q. These occur every other Fibonacci step and their successive q have bounded ratios (from the continued fractions of α, or directly Fibonacci's exact geometric signed error). The path yields |G(x+h)−G(x)|≤8qε. Since g=G' has a fixed Lipschitz constant, comparing this difference quotient with g(x) bounds |g(x)|≤C'(q² ε+1/q) uniformly. Choose q comparable to ε^(−1/3). For noiseless data taking q→∞ forces g(x)=0, so this also proves uniqueness.

**Lower bound and rational settings.** Take G(x)=d n^(−2) cos(2π n x/a), where d is fixed sufficiently small for the derivative perturbation to respect the positive baseline and fixed Lipschitz prior. This is exactly even at 0 and a/2. Its difference under the third reflection is bounded in absolute value by 2d n^(−2)|sin(π n α)|, hence ≤C/n³ on the Fibonacci subsequence, uniformly over *all* available u. Its derivative reaches order 1/n in the fixed nonempty core for large n. Compare opposite perturbations of one physical coefficient; they can share a common noisy record with ε comparable to n^(−3), while concentration and the other parameter are unchanged. Bounded denominator ratios give the lower order for all small ε. If b/a is rational, the same nonconstant oscillation is exactly even at all three means for n a multiple of the denominator; two means alone always admit such an exact ambiguity. For a Liouville ratio, arbitrarily good rational approximations similarly prevent a fixed-power uniform noise bound along subsequences. These are measurements at ideal exact compositions: nominal manufacturing precision is not assumed.

## Nonconstant steady coefficients: use a calibrated transport coordinate

The same voltage inverse extends to steady profiles, without any assertion of dynamic symmetry, in the more general scalar flux model `0=−D(c)c_x+q(c)J` with q and D continuous, D/q strictly positive and bounded on the chosen range. Define ξ(c)=∫ᶜ D(v)/q(v) dv. At steady state ξ_x=J; therefore in the interruption experiment
```
V_off = ∫_(ξ_left)^(ξ_right) [W(c(ξ)) c'(ξ)] dξ,
V_on−V_off = ∫_(ξ_left)^(ξ_right) ρ(c(ξ)) dξ.
```
Here c'(ξ) denotes the inverse-coordinate derivative, not a spatial derivative. Quantify centers and amplitudes in ξ rather than in c, choose the same three-center design, and apply the previous proof to the two displayed integrands. If c'(ξ) is bounded away from zero and is Lipschitz, the rate transfers to W and ρ in the original coordinate. A single registered steady concentration profile spanning the needed concentrations calibrates ξ differences by J[x(c)−x(c_ref)]; this does not separate D from q(c). With a known compressibility or solvent flow correction the scalar flux equation must first be justified independently; it is not automatic.

Keeping ξ-centered endpoints as amplitude changes generally requires *changing* the actual initial mean: for pair μ±u in ξ, the necessary conserved mean of c is the uniform average of c(ξ) on [μ−u,μ+u]. Thus three ξ centers in this extension are not three fixed physical mean preparations. Already-known or independently calibrated coordinates are required for the sharp noise claim. If verified endpoint coordinate errors are at most η, bounded integrands perturb primitive differences by O(η), so the same interval-inversion upper bound with ε replaced by ε+Cη controls the two transformed integrands; treating coordinate errors as realized voltage errors in a real instrument would require calibration.

## Relation to protocols

The main fixed-mean theorem concerns binary electrolyte with known constant D and q, true corrected bulk voltage and known uniform means. It does not infer thermodynamic factors in an unknown transference frame, provide true symmetric histories for cells with material-dependent solvent transport, or compare any cited experiment. Approximate concentration symmetry, electrode offsets, incomplete range of u, and correlated or input noise need separate stability bounds. Full function data are not three scalar readings: there are three means, each with a continuous span of steady polarizations. The result gives a concrete failure of relying on a single mean or merely using a second mean, and an exact conditional noise rate for this ideal design.

Run `python3 check.py | cmp - replay.txt`. The checker verifies model algebra, Fibonacci-scale shifts and vanishing two-center readouts, not the proof or an experiment. No journal rank or priority is asserted.
