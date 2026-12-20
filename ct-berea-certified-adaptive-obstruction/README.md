# A lower bound on what exact adaptive voxel reads can certify

Research stage, author self-check, not peer review or a physical conductivity experiment. For a fixed Berea CT crop and the synthetic one-voxel binary uncertainty set, this package bounds **from below** the residual uncertainty in a continuous Dirichlet conductivity coefficient after any chosen exact queried cell labels. It complements the [sufficient readout certificate](../ct-berea-convex-guaranteed-active-reads/README.md): neither is a bound for all possible physical assays or for stronger geometry priors.

## Fixed-phantom worst width

Let l≤u be the lower and upper binary masks, x one allowed true label mask, and K the monotone continuous conductance for the outer-face electrode model. The uncertain true-high set P is x minus l, and the uncertain true-low set N is u minus x. A transcript that reads H⊆P and L⊆N leaves two valid completions: l with H added, and u with L removed. Their K values are the actual deterministic interval endpoints over all allowed completions, by monotonicity. Consequently the smallest width possible with k exact reads on this fixed phantom is

```
min_{h+s≤k} [
    min_{L⊆N, |L|≤s} K(u without L)
    − max_{H⊆P, |H|≤h} K(l with H)
].
```

Indeed the two groups of exact reads are disjoint and the choices attaining both extrema can coexist in one transcript. Query repetitions give no extra cell constraints. The equality describes an *omniscient* selection of the smallest interval along this phantom, so its **lower bound** obstructs every adaptive or nonadaptive selection, without requiring a decision-tree model of the selector. It requires a deterministic all-completions-valid interval for that transcript; it does not rule out a randomized confidence interval, a statistical prior, or aggregate data.

## Crossed variational trials

The primal witness now lives at l (not u): potential energy at l gives an upper bound on K(l); each true-high revealed voxel increases that trial by a nonnegative exact score. Maximizing over up to h such labels adds the h greatest scores, regardless of who made the reads. The dual witness lives at u (not l): start from its upper resistance and each true-low revealed voxel increases that trial resistance. Add the s greatest such increases, then invert to obtain a lower conductance bound. These local energies are additive for fixed fields by disjoint interiors. This **reverse pairing** gives a width *lower* bound, unlike ranking with the ordinary interval certificate fields. Read-out dependence of the actual PDE optimum is not neglected: feasible but suboptimal witnesses still give safe bounds for every completion.

A menu of trial fields may be used: at each budget take the smallest of the upper bounds and the largest of the lower bounds before comparing all possible splits. The proposed Q1/RT0 fields may use the full nominal phantom when checking this retrospective impossibility result; an online observer is not given those labels. The certificate code penalizes the responses that would most damage the *opposite* trial: on eligible high-to-be-added cells choose surrogate trial coefficient q/1000 in the primal solve; on eligible low-to-be-removed cells choose 1/q in the dual solve. It uses q in {1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1000}. These are trial-design weights only. Energies are evaluated under the original binary model and exact converse labels. Potentials have their exact outer Dirichlet traces, and integer fluxes are checked for exact divergence, zero side trace and balanced total inflow/outflow. Integrals and outward rounding are rational. The physical conductivity is K/64 here, since the length is 64 and electrode area is 64².

## Certified continuum benchmark

Requires the same true central 64³ image, conductivities 1 and 1/1000, 37,949 uncertainty cells, and morphology band as the precursor. The exact label oracle returns the known voxel label of the original segmented fixture for this evaluation. The reported entries are rounded **down** lower bounds valid against every choice of up to the number of reads, including adaptive choices; they are absolute model-coefficient widths, not relative errors:

| Read budget | Certified minimum residual width |
|---:|---:|
| 0 | 0.077933579 |
| 1 | 0.049613718 |
| 4 | 0.038290662 |
| 16 | 0.032588517 |
| 64 | 0.028858001 |
| 256 | 0.023525663 |
| 1024 | 0.014922846 |
| 2048 | 0.009171962 |

On the same PDE and read model, the unweighted fields alone give no positive lower bound already at four reads. The reweighted witnesses are what support the larger-budget guarantee. The lower bounds are for one fixed crop and contrast, and may not equal the true optimal residual width. This is not an instrument resolution or a sample-size guarantee in a real geological experiment. Changing the uncertainty set, even by adding aggregate counts, changes the possible completions.

## Variational relaxation and relation to robust optimization

At a fixed h, the best possible primal upper trial is the minimum over potentials of baseline energy plus the sum of the h largest eligible cell increments. This is a convex minimization: the top sum is the maximum of finitely many convex sums. Equivalently introduce a threshold t≥0 to write top_h(f)=min_t [h t+sum_i(f_i−t)_+]. The same argument applies to the resistance objective for fixed s over divergence-free unit fluxes. This is a standard cardinality-budget robust construction ([Bertsimas–Sim](https://doi.org/10.1287/opre.1030.0065)); the application here is to the two opposite witnesses, then to a read-transcript obstruction.

There is a useful exact description of each relaxed optimum. The polytope 0≤z_i≤1, sum z_i≤h (integer h) is the convex hull of binary changes of size at most h; a vertex with fractions otherwise admits either a balancing two-coordinate perturbation at the sum bound or a one-coordinate perturbation. For fixed admissible potential the energy is affine in z, and for each z it is continuous convex in the potential in its H¹ affine space. [Sion minimax](https://doi.org/10.2140/pjm.1958.8.171) (compact convex z-polytope) swaps max over z with min over potentials. Thus the best robust primal trial exactly bounds the maximal **arithmetic-softened coefficient** conductance, not necessarily the maximal binary one. The dual swap instead gives maximum resistance with resistivity affine in z, i.e. harmonic softening of conductivity. The two relaxations generally do not describe the same fractional materials, and their solutions need not be physically realized. In a two-resistor series toy with one cell upgrade from 1/10 to 1, binary maximum is 1/11, while allowing equal half upgrades gives 11/40 in the same units. For two parallel unit conductors with one allowed downgrade to 1/10, the binary minimum is 11/10, but harmonic half downgrades give only 4/11. The code does not compute the entire robust minimization; its checked interval uses just the fixed trial bank.

## Replay

Original [PoreSpy fixed fixture ZIP](https://github.com/PMEAL/porespy/blob/f07cc80dd57355080866bb3489896a3e05626ddc/test/fixtures/test_berea.zip), NumPy/SciPy. The checker verifies the compressed and raw hashes; no source image is copied. The menu replay can take a few minutes.

```sh
sha256sum -c SHA256SUMS
python3 toy.py | cmp - toy-replay.txt
OPENBLAS_NUM_THREADS=1 python3 check.py test_berea.zip | cmp - replay.txt
```
