# Tightening the voxel continuum bracket: an exact diagonal graph for Q1 and an RT0 graph preconditioner

Author-side checked finite-element algebra, not independent review or novelty claim. Standard conforming trilinear potentials and rectangular [RT0 fluxes](https://mate.unipv.it/brezzi/papers/ecm0041.pdf) are well established. The scope here is the exact scalar-cube identities useful for the [earlier staggered graph bracket](../ct-two-staggered-graphs-continuum-bracket/README.md) and their practical use in certified transport of a fixed CT voxel model. This does not identify an experimental conductivity or a convergence rate uniform in contrast.

## Q1 upper problem is an exact face/body diagonal resistor network in 3D

For a cube of edge h with scalar constant σ, use tensor-product vertex basis for the trilinear Q1 potential. In one dimension, take unit-interval mass M=(1/6)[[2,1],[1,2]] and stiffness A=[[1,−1],[−1,1]]. The cube stiffness is
σ h [A⊗M⊗M + M⊗A⊗M + M⊗M⊗A].
A local diagonal entry is σh/3. For two different cube vertices their Hamming distance in the three binary coordinates determines the off-diagonal entry: distance one gives (−4+2+2)σh/36=0; distance two gives (−2−2+1)σh/36=−σh/12; distance three gives (−1−1−1)σh/36=−σh/12. The four nonzero off-diagonal neighbors of each vertex therefore have positive resistor conductance σh/12. With shared-edge contributions added, the **exact Q1 continuum trial energy** is the graph energy with face and body diagonal connections only (16 undirected connections per cube before assembly), not the axial graph energy used as the looser Jensen upper bound. Conforming Dirichlet/insulating model boundary conditions are handled by nodes on the true outer faces, as earlier.

This exact nonnegative graph representation relies on cubic voxels, scalar isotropic coefficients per voxel, and 3D Q1. Anisotropic or noncubic local stiffness can have off-diagonals of the opposite sign, and a naïve resistor implementation there is not justified.

## RT0 lower problem and spectral equivalence to the half-cell graph

Use lowest-order H(div)-conforming fluxes described by their actual shared face currents (zero on insulated sides). In unit cubes, for one coordinate component of a cell with reciprocal conductivity r, and its two oriented endpoint currents s,t, the true complementary energy block is
r(s²+st+t²)/3.
Its graph-diagonal half-cell counterpart is r(s²+t²)/2. The difference between graph and RT0 is r(s−t)²/6 and the two eigenvalues of the RT0 mass matrix relative to the half-cell diagonal are 1 and 1/3. In general cubic size h both local current-energy blocks carry the same positive h^(2−d) factor. Thus after assembly and restricting away the fixed insulating face currents, M_D/3≤M_RT≤M_D as quadratic forms. No coefficient lower/upper ratio appears in these two algebraic constants.

Let D be cell divergence with independent exterior electrode-face currents present. The flux for unit **voltage** solves the quadratic mixed system M_RT j+Dᵀp=b, D j=0, where b encodes the terminal voltage on the exterior faces. The pressure Schur complement is D M_RT⁻¹Dᵀ. Its preconditioner D M_D⁻¹Dᵀ is exactly the cell-centered harmonic graph Dirichlet Laplacian with half-cell terminal links. Inverse order yields a spectrum in [1,3] when the latter is applied as an *exact* preconditioner (actual iterative approximations need their own bounds). Multiplying by M_RT⁻¹ is a set of independent positive tridiagonal solves, one along each same-component column; only opposite faces within the same cell couple. This holds for fixed electrode/side boundary types in the model.

The computed mixed flux need not be trusted as exactly divergence-free: round it rationally and route the exact integer residual along each axial cell column to the far electrode, then verify zero cell divergence, zero insulating normal trace and shared total source/sink current. Its RT0 energy after normalizing unit current is then a lower certificate. A rounded Q1 potential preserving exterior voltage traces remains a valid upper certificate. Neither iterative tolerance alone is a proof.

## Ordering with the simple graphs

The earlier harmonic cell-center graph unit-flow feasible set is the same face-current conservation set as the RT0 field, but uses M_D; hence G_cell ≤ G_RT0 by complementary-energy comparison. The exact Q1 minimizer stays above the true continuum response, and Jensen gives G_Q1≤the axial vertex graph upper. In total
G_cell ≤ G_RT0 ≤ G_cont ≤ G_Q1 ≤ G_vertex-axial.
Nested Q1 and RT0 fields under voxel refinement are conforming, so the central finite-element interval also narrows monotonically and converges for the fixed positive voxel coefficient, or simply inherits convergence from the outer graph bracket. These brackets concern the same continuum mixed-boundary box. Boundaries on *centers* of terminal cell layers omit half cells and are a different graph convention.

Run `python3 check.py | cmp - replay.txt` for all 64 exact trilinear local stiffness entries, resistor row balances, and rational RT mass inequalities. No sample or solver output is used by this proof check.
