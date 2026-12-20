# Unknown fixture compliance: an exact mixed-mode cohesive calibration gauge

Author self-check. Uniform memoryless potential traction tested in series with a linear mechanical frame; no moving crack, inertia, cyclic damage or measured frame corrections. Classical indentation calibration already recognizes the additive deformation of sample and load frame ([Van Vliet, Prchlik and Smith](https://doi.org/10.1557/jmr.2004.0036); [Kholkhujaev et al.](https://doi.org/10.1016/j.precisioneng.2023.02.005)). Here we give the exact nonlinear conservative gauge for full vector readout and show how multiple *additive* fixture adjustments can leave the ambiguity untouched despite globally stable load paths. This concerns a different uncertainty from the [known-fixture scalar sweep](../cohesive-uniform-sweep-positive-rate/README.md) and [mixed-mode radial sensor](../cohesive-mixed-mode-radial-only/README.md).

Let t=T(x)=∇Φ(x) be the unknown cohesive traction at local jump x∈R^d. The full measured actuator displacement and force are h=x+(C+D_j)t and t, with common unknown symmetric positive compliance C and known additive changes D_j such that the total compliance stays positive definite. Even all exact actuator curves for **arbitrarily many** additive changes do not identify T or C.

## Exact conservative gauge, same energies and fracture work

Take any symmetric matrix S with sufficiently small norm that C+S and all relevant totals remain positive and x′=x−S T(x) is a bi-Lipschitz bijection (for example ||S|| Lip(T)<1; use the contraction equation x=x′+S T(x)). Define
     
    C′=C+S,   T′(x′)=T(x),
    Φ′(x′)=Φ(x)−(1/2) T(x)^T S T(x).

Here the prime on Φ′ denotes the new potential, not differentiation. Differentiating proves dΦ′=t·dx′, so the transformed law is still conservative. The observable identity h=x′+(C′+D_j)t holds for every j and every equilibrium. If comparing global equilibrium selections rather than simply their stationary graphs, for any fixed setting the equilibrium energy Φ(x)+(1/2)t^T(C+D_j)t is unchanged under the transformation, as the two quadratic shifts cancel. Thus with the mapped admissible law domain (or whole space) any global minimizers correspond exactly whenever interior stationary conditions describe them. In particular stable single-valued curves are preserved. No assumption is made about a time-dependent frame or damage history.

At zero traction the *opening endpoints* also remain unchanged. The *entire fracture work* between zero-traction endpoints is invariant, since ∫ t·dx′=∫t·dx−[t^T S t]/2. Genuine additional knowledge of the full local opening during loading, rather than zero-load endpoints, is needed to fix the gauge.

Concrete scalar example: T(x)=x(1−x) on [0,1], zero outside, C=1/4 and S=1/8. For any D_j∈[0,1/4], both models are strongly monotone in the drive/graph sense: the unprimed Lipschitz bound is 1 and C+D_j≤1/2; the primed bound is at most 8/7 and C′+D_j≤5/8. Both end openings are 0 and 1, both peak force 1/4, both work 1/6. The peak local openings differ, 1/2 vs 15/32, despite exactly identical actuator traces. At D_j=0 their peak actuator displacement is 9/16. Descending slopes retain their sign under a scalar near-identity gauge, not merely the force range.

## Readouts or designs that eliminate the gauge

* **Absolute local vector openings.** At known applied tractions t_i, a calibrated local x_i gives C t_i=h_i−D_j t_i−x_i. Knowing d linearly independent t_i therefore fixes C and the physical law on the tested graph. If the span has rank r<d, symmetric perturbations vanishing on that span retain (d−r)(d−r+1)/2 residual degrees of freedom near an interior truth. Zero-traction endpoint openings give no constraint.
* **Only along-load local opening.** A scalar t_i·x_i gives the quadratic form t_i^T C t_i. For arbitrary symmetric compliance, a spanning set of the rank-one matrices t_i t_i^T identifies it (d(d+1)/2 independent scalar directions suffice in this model). This is a calibration algebra statement, not a sensor layout recommendation when errors and bandwidth matter.
* **Genuinely multiplicative reconfiguration.** If two settings are known to obey h_j(t)=x(t)+(a_j C+D_j)t with distinct known a_j and the *same selected local jump at each force* on an invertible branch, then subtraction at equal force delivers (a_2−a_1)C t. Enough spanning forces identify C without local displacement images. Merely adding a known D_j never does. Equal force alone does not align different pre- and post-peak branches when the law is non-injective; such branch matching must be certified separately.

Run `python3 check.py | cmp - replay.txt` for exact example algebra and compliance reconstruction signs. The aperture law shape and fixture ratios are synthetic mathematical cases, not a validation of apparatus linearity.
