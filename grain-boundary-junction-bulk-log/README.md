# A logarithmically small conducting bulk changes the triple-junction law

Author-checked mathematical result, not independently reviewed or measured. This restores a conducting bulk to the [same thin-arm hexagonal junction](https://github.com/SHIN09-git/microstructure-transport-limits/blob/eb8668f6eb86ff29f989a6ce5b8bc31113ee4696/grain-boundary-junction-core/README.md), with potential continuity everywhere, including between grains and highly conducting arms. [Sinzig et al.](https://doi.org/10.1149/1945-7111/ad36e4) use reduced charged-boundary transport and a phenomenological bulk exchange model; this note treats a different literal continuity model and does not contradict their experiments or assume their parameters.

## Setup and quantitative statement

Use a regular hexagon D of side one and apothem a=√3/2 as the fixed outer specimen. The core is εD, conductivity λ>0 fixed. On alternating sides of εD, attach straight arms of width ε, normal to those sides and terminating on the parallel sides of D. They have length L_ε=a(1−ε), conductivity σ_i/ε with fixed σ_i>0, and constant voltages U_i at their exposed tips. The three remaining bulk sectors in D have common conductivity η∈(0,1]; other outer edges are insulating. The plane energy E_ε,η(U) is the minimum of ∫ conductivity·|∇u|². For constant axial loads this is also the prismatic model per unit length. Λ=√3 P is the known unit-core matrix, with P projection off constants. Let α=2π/3 and τ_ε=η log(1/ε).

There is C independent of η and ε small such that

    |E_ε,η(U) − min_d [Σ (σ_i/a)|U_i−d_i|²
                          + λ dᵀΛd
                          + (τ_ε/α) Σ_cyclic |d_i−d_(i+1)|²]|
    ≤ C (ε+η) ||PU||².

Thus when η→0 with τ_ε→0 the insulated-core model is recovered. At finite positive τ the bulk adds an order-one *parallel* junction coupling, even though its conductivity tends to zero. If η→0 and τ_ε→∞, the limit enforces equal junction voltages. For η fixed positive the bound does **not** remove the macroscopic bulk energy and is not a claim of convergence to an ideal graph alone. In the symmetric case σ_i/a=k, the critical reduced core coefficient is λ√3+9τ/(2π), and the terminal coefficient is k times that number divided by k plus that number.

## Lower bound

Subtract the constant mean of U and scale to ||PU||=1; use bounded-energy competitors, which suffice for the infimum because the common-seam upper trial below has uniformly bounded energy. For each arm let d_i be the mean of its seam trace at x=0 and m_i(x) its rescaled transverse mean. Jensen and the one-dimensional minimization bound the mean energy below by (σ_i/L_ε)|U_i−d_i|². The arm energy splits into mean and fluctuation energies. Bounded energy gives bounded d_i and |m_i(x)−d_i|≤C√x.

In the core compare with the fixed mixed harmonic solution at constant voltages d. Splitting off that solution gives the core lower bound λ dᵀΛd plus its linear cross term with the seam fluctuations, after dropping nonnegative residual energy. The edge flux is L² with norm ≤C||Pd|| by the fixed 120° mixed corner estimate in the parent. Hence, by the parent arm-trace bound and the fluctuation arm energy, the cross term is absorbed with error at most C ε. Replacing L_ε by a in the positive mean arm lower bound can only decrease it.

Choose large fixed C₀ and small fixed r₀, independent of ε. At each radius C₀ ε<r<r₀ the grain arc between neighboring strip sides has opening
    α_ε(r)=α−2 arcsin(ε/(2r))≤α.
Its angular energy is at least the squared difference of the two side voltages divided by r α, by one-dimensional Cauchy–Schwarz. The side coordinate in either neighboring arm is x(r)=sqrt(r²−ε²/4)−aε, with Jacobian comparable to one on this interval. The mean side voltages differ from d_i by O(√r), whose integral against dr/r is O(1). For a side fluctuation e_i, the transverse fundamental theorem and the arm energy give ∫ |e_i(x)|² dx ≤ C ε². Consequently ∫ |e_i(x(r))|² dr/r ≤ C ε, and its integral in absolute value against dr/r is ≤C sqrt(ε log(1/ε))=O(1). These are ordinary trace inequalities, interpreted for almost every r. Writing the side difference as d_i−d_j + error and keeping its nonnegative square bounds the integrated angular energy below by

    (1/α)|d_i−d_j|² log(1/ε) − C.

Multiply by η, add all three sectors, and minimize the sum over the actual d. This gives the lower side with O(ε+η).

## Upper bound

For any bounded d, take affine arm potentials A_i(x) between d_i and U_i, constant transversely, and the mixed harmonic core with constant contact voltages d_i. In each grain on the middle annulus use linear interpolation in angle between the side values A_i(x(r)) and A_j(x(r)). They differ by d_i−d_j+O(r). Since α_ε(r) is bounded away from zero and differs from α by O(ε/r), the angular integral is exactly its quoted logarithmic leading term up to O(1). For the radial part, derivatives of the side angles are O(ε/r²), and derivatives of the side voltages are uniformly bounded; the radial energy is bounded by C∫(1+ε²/r⁴)r dr=O(1).

The inner pieces have uniformly bounded *unweighted* energy after scaling by ε. In those coordinates the grain domains inside radius C₀ are fixed polygons cut by a circle, and boundary data comprise the harmonic core trace, affine arm sides with uniformly bounded scaled slope, and the angular interpolation on that circle with uniformly bounded norm. At a Dirichlet/Neumann corner the core trace tends to d_i and differs from it by O(dist^(3/4)), with derivative O(dist^(−1/4)) on the Neumann side by the wedge expansion. Hence the pieces fit H^(1/2) on the whole scaled boundary; in fact the derivatives on the separate arcs are square integrable and point values match at the joins. A fixed bounded trace right inverse gives the claim; the plane gradient energy does not change on scaling back.

On each outer grain beyond r₀/2 an alternative uniformly Lipschitz blend is available: take distance to each of its two straight side lines, and interpolate the two affine side voltages (evaluated at clipped longitudinal projections) using the distance to the opposite side as weight. The sum of the distances is bounded below on this outer set since the lines are nonparallel and meet within O(ε) of the origin. Interpolate smoothly in radius with the polar construction over an annulus of fixed positive radii. Outer boundaries are free except the arm tips; the exact shared side voltages ensure admissibility. Thus the remaining bulk costs O(η).

These trials prove the upper side, because minimizing d is uniformly bounded by the common-seam competitor. Replacing L_ε by a introduces O(ε). No statement uses asymptotic regime assumptions about η beyond its boundedness; only the interpretations of limiting networks require η→0.

## Replay and interpretation

The mechanism is the familiar polar energy of a voltage mismatch integrated over logarithmic radial scales. The added quantity is the explicit coupling in this full continuous core-plus-arms-plus-bulk geometry and its error, not a newly discovered angular-energy inequality. The result predicts which bulk/junction scales a continuum model must separate, and is not a material measurement or a proposed fabrication tolerance.

Run python3 check.py and compare replay.txt. This checks the exact arc resistor law on finite angle partitions and the symmetric-network formula; it is not a numerical simulation of the full domain.
