# Outcome-independent certified improvement from sparse phase reads in a resistor image

Author-side checked finite-graph theorem, not an instrument result, priority claim, or statement that a point can be measured at negligible cost. Dirichlet energy, unit-flow energy and Rayleigh monotonicity are standard ([Doyle–Snell, Random Walks and Electric Networks](https://math.dartmouth.edu/~doyle/docs/walks/walks.pdf), [Spielman, spectral graph theory](https://cs-www.cs.yale.edu/homes/spielman/sagt/sagt.pdf)). This note applies them to an explicit **both possible labels** query ranking. It gives certified interval shrink without resolving a new graph for each queried subset, and is intended for a subsequent real-image synthetic-label-uncertainty replay.

## Admissible image and certificates

Consider a fixed finite bipartite graph (e.g. the face-neighbor grid) with two electrode terminals or two equipotential faces, known positive low/high phase conductivities, and a chosen positive monotone rule g(e) in the binary labels of its two cells (e.g. harmonic face averaging). Some vertex labels are known and others unconstrained. Complete all unknowns as low or high to obtain lower and upper networks. A feasible unit-voltage potential V on the upper network gives an upper bound U on the effective conductance. A feasible unit-current flow J on the lower network gives a dissipative energy R_d and lower bound L=1/R_d. Feasible here means the electrode boundary conditions and exact zero interior divergence, not an approximate solver convergence flag. One need not know an exact optimizer in either model.

For an unknown vertex v, let
* A_v be the decrease of upper trial energy of V if v alone is set low in the upper completion. It is the sum over incident edges of (old g−new g) (ΔV)².
* B_v be the decrease of lower trial resistance-energy of J if v alone is set high in the lower completion. It is the sum over incident edges of (old 1/g−new 1/g) J_e².
Both are nonnegative and computable from known completions, trial fields and local rules without reading the true candidate labels. All energies here are conductance/resistance normalized to terminal excitation 1. If a normalized effective coefficient multiplies conductance by a geometric factor, apply that factor to all width statements consistently.

## Reading a checkerboard subset

Pick unknowns S in one bipartite color. No edge has two selected endpoints, so the two energy changes across revealed labels are additive. If S₀, S₁ are the observed low/high subsets, reuse the two trial fields to obtain the simultaneous rigorous interval
[ 1/(R_d−∑_{v∈S₁} B_v),  U−∑_{v∈S₀} A_v ].
The lower endpoint is valid because the former J remains a feasible unit current for the updated lower-completion network (currents, not potentials, are conserved). The upper endpoint is valid because V still fixes the two electrode voltages. Monotonicity encloses every completion of the unqueried cells. Exact resistance energy in the denominator is strictly positive since J is nonzero and weights remain finite positive.

Since 1/(R_d−b)−1/R_d≥L² b, the guaranteed improvement of the original certified width is at least
∑_{v∈S} min(A_v, L² B_v),
**whatever labels are found**. An analogous log-ratio shrink guarantee is ∑ min(A_v/U, B_v/R_d), by −log(1−z)≥z. These are guarantees against the original certificate gap, not against each sample’s unknown exact conductance interval. Either signed score could be zero and the lower bound can be pessimistic. With a fixed sample budget k, choosing the largest min-scores within either color maximizes this particular certified modular lower bound on the chosen color; choosing the better color obtains at least half the unconstrained top-k sum of these nonnegative scores by splitting an unconstrained top-k set into its two colors. It is not generally a global minimax-optimal readout strategy. In contrast, ranking by A_v+L² B_v is a prioritization heuristic (or a uniform-marginal average lower-bound ranking), not an outcome-independent guarantee; useful to compare if guarantees are tiny.

One may resolve updated extrema and re-rank after a batch; doing so can improve both bounds beyond this no-resolve certificate. Reading sites on both colors require explicit shared-edge accounting, or batch separation; additive gains are not valid for adjacent simultaneous reads without checking.

Run `python3 check.py | cmp - replay.txt` for a complete rational enumeration of all outcomes on three independent sites in a small resistor grid, including exact optimal conductances, both trial certificates and the minimum-shrink theorem. Synthetic graph only.
