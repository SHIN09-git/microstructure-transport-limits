# Two field-weighted phase probabilities and a transport confidence interval

Author-side proof/check; not an instrument experiment. This uses an exact registered phase-bit oracle, a fixed sampling budget, and a known binary uncertainty band on a real Berea CT geometry. The result is **confidence coverage over randomized reads of each fixed unknown mask**, not an interval correct for every label completion of each transcript. The latter, much stronger requirement is treated separately in [the deterministic obstruction](../ct-berea-certified-adaptive-obstruction/README.md).

## Certification from two weighted phase probabilities

Use the fixed trials and notation U, R, a_i, b_i of the [continuum label-read certificate](../ct-berea-convex-guaranteed-active-reads/README.md). Let A=sum a_i and B=sum b_i across all eligible cells. If the whole unknown mask were read, the two trial updates would be A p_A and B p_B, where p_A is probability of a low label for a draw weighted by a_i, and p_B is probability of a high label for a draw weighted by b_i. Thus [1/(R−B p_B), U−A p_A] is the interval from these fields after *all* exact labels are known. The fields need not be optimal. If one total weight is zero, its correction is zero without sampling. These weighted probabilities generally are not geometric porosity.

To avoid reading every cell, draw independently with replacement from each weight distribution and form one-sided exact binomial lower bounds l_A,l_B, each with error probability at most δ/2. Then

```
[ 1/(R−B l_B), U−A l_A ]
```

is valid with probability at least 1−δ, by monotonicity and a union bound. If endpoints cross, return the original valid bracket. The implementation approximates the lower tail root using a standard numerical inverse only to choose a candidate grid point; it then checks the exact integer upper-tail inequality at that candidate. Any point with upper-tail ≤δ/2 is conservatively below the one-sided root; for each fixed p the admissible root rises with observed success count. Even if different candidate approximations are chosen, they cannot exceed the exact monotone roots. Nothing here permits a post-hoc chosen budget or sequential stopping at the same coverage level.

## Share an exact draw between the two sides

Let w_A and w_B be the two normalized weights. Put m_i=max(w_A,i,w_B,i) and M=sum m_i, so 1≤M=1+TV(w_A,w_B)≤2. Draw i with probabilities m_i/M and read the phase once. To include the draw in side t, accept it using an auxiliary fresh coin with probability w_t,i/m_i. The marginal joint probability of accepting i into side t is w_t,i/M. Conditional on the accepted positions in the stream *as slots rather than as coordinates*, the accepted coordinates are independent with law w_t. Conditional only on the accepted number, they still have this same independent law. Therefore the side-specific binomial lower bound is valid after conditioning on its own accepted count; the two sides can be dependent because the final union bound does not require independence. Zero weight sites never needed by either side are not drawn. Each channel accepts in expectation n/M of n draws. This maximizes the common acceptance fraction among one-proposal rejection schemes that accept at fixed coordinate-dependent rates for both desired marginal laws: any common fraction c forces proposal mass at least c max(w_A,i,w_B,i) at each i, hence c M≤1. It does not imply universally narrower finite-sample confidence intervals or minimize query complexity over all algorithms.

Exact labels can be cached on repeated draws: conditional on the fixed geometry, the random index draws remain independent, even though some indices repeat. If uncertain cell positions are not registered or labels from the instrument may be wrong, the stated simple binomial experiment is not valid as written. If at most e distinct cached cells reported success incorrectly per channel, a conservative extension is to subtract the largest e successful-label multiplicities from that channel's success count (clip at zero) before taking the monotone binomial lower limit. This uses actual multiplicities, not e as if all draws were distinct; the table does not simulate this extension.

## Frozen Berea numerical illustration

Same 64³ crop, one-voxel band and contrast 1000 as the earlier fixture. The proposal is determined from the two original extremal trial fields before any nominal labels enter. The exact integer sampling check has M≈1.568320, hence expected total channel acceptances ≈1.275× the number of drawn labels. The medians below are descriptive over 12 fixed-seed trials per row and mode, with independent predetermined budgets and δ=0.05 **per single interval**. They are not a simultaneous repeated-experiment coverage claim.

| Exact draws | Split-stream median width reduction | Linked-stream median width reduction | Linked median total acceptances |
|---:|---:|---:|---:|
| 32 | 23.10% | 22.87% | 41.5 |
| 64 | 26.86% | 30.17% | 80.5 |
| 128 | 29.95% | 32.48% | 162.5 |
| 256 | 33.20% | 35.93% | 327.0 |
| 512 | 35.73% | 37.28% | 657.5 |
| 1024 | 39.00% | 38.08% | 1316.0 |

Median distinct linked reads are 495 of 512 and 959 of 1024 (the rest can reuse unchanged labels). A few side-probability lower bounds exceed the true corresponding probability obtained from the fully known offline fixture; such events are possible by design and are recorded in the replay. Every illustrated interval nevertheless contains the independent certified nominal interval [.1132194,.1185513] for this crop. This example establishes neither empirical 95% physical coverage nor dominance of linked sampling at every budget. Keep the full-resolution cell-registration and noiseless phase-label cost assumptions explicit.

## Replay

Get the [original pinned PoreSpy ZIP](https://github.com/PMEAL/porespy/blob/f07cc80dd57355080866bb3489896a3e05626ddc/test/fixtures/test_berea.zip); no image redistribution. The real checker needs NumPy/SciPy, confirms original archive and raw hashes, and uses exactly sampled integer weights and exact rational trial energies. The toy checker validates acceptance marginals and 473 finite-grid binomial coverage tests.

```sh
sha256sum -c SHA256SUMS
python3 toy.py | cmp - toy-replay.txt
OPENBLAS_NUM_THREADS=1 python3 check.py test_berea.zip | cmp - replay.txt
```
