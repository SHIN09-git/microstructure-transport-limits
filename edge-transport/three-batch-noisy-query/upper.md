# A third measurement batch reduces the two-batch scale penalty

Consider the known nominal thick D7 templates, R=sqrt(r). Assume
arbitrary unknown common translation, each residual coordinate error
≤cR (safe margin), and conditional read error probability at most
(1-gamma)/2 after each actual point is chosen, given all prior history.
Use the two coarse stripe arrays from the existing registration proof:
a fixed x grid paired separately with O(R^-1) y and z grid lines.
The total number M of stripe tests is O(1/R). Each stripe test is an
AND of two raw probe bits, and only K=O(1) of its test sites can be
truly positive or position-uncertain: all are confined to finitely
many transverse strips of width O(R) on a grid of spacing Θ(R).
This bound is deterministic and uniform over translation; no noise
assumption on the uncertain sites is required.

There is a genuinely three-batch plan, with positions/repeats fixed
within each batch, taking worst-case
O(gamma^-2 R^-1 log log(4/R))
reports for a fixed error probability at most 1/8. For fixed p and confidence this improves
over the matched two-batch order R^-1 log(2/R); the full adaptive
order R^-1 is still better. The matching high-noise lower bound is proved in [lower.md](lower.md). Noise and position bounds are ideal oracle parameters.

1. Use O(gamma^-2 log log(4+M)) repeats per raw endpoint to screen
   every stripe site. Separate majorities and AND have error ≤delta
   at stable sites by the conditional mgf estimate. Set
   delta≤min(1/(32(K+1)), 1/log^2(4+M)); choose universal constants.
   Keep all sites whose screen is positive. False negative probability
   for any stable positive is ≤K delta. Expected number of survivors
   is ≤K+M delta even for dependent errors: stable negatives pass
   with conditional probability ≤delta and uncertain sites count ≤K.
   If the survivor count exceeds 32(K+M delta), mark this run as a
   failure and reserve no further reads for it. Markov bounds this by 1/32.
2. Once batch 1 is complete, allocate O(gamma^-2 log(4+M)) repeats
   per endpoint for every survivor, at the same nominal locations.
   All non-survivors default to zero. Union bound over at most M sites
   makes stable retest errors collectively ≤1/32. The false negative
   screen failure above is ≤1/32. The deterministic first two batch
   budget is O(gamma^-2 [M log log(4+M)+(K+M delta) log(4+M)]),
   which is O(gamma^-2 M log log(4+M)) in this fixed geometry.
   On the good event, the final Boolean stripe arrays satisfy the
   same erosion/dilation bracket as exact positional-jitter reads.
   Recover each fractional position using the wide-span and midpoint
   rule, which needs no further probe in these fixed arrays.
3. From that completed register, request all backbone gate probes
   in one macrocell, at protected nominal radius R/2. They form
   a fixed finite target list. With O(gamma^-2) repeats per site,
   conditional majority and a fixed union bound make the class error
   once correctly registered ≤1/32.

The single run errs with probability at most 1/8 by the union bound.

## High-confidence improvement: use a conditional binomial cap, not run replication

In fact replace the fixed-confidence budget by
O(gamma^-2 M [log log(4+M)+log(2/alpha)]) uniformly in alpha.
Write H=log(8/alpha). In batch 1 choose delta≤min(alpha/(8(K+1)),
1/log^2(4+M)), costing O(gamma^-2[H+log log(4+M)]) per site.
With high probability each stable positive survives as above.
Let F be survivors among stable negative sites. These sites and their
ideal statuses are fixed by the underlying template, translation,
and planned first grid, not selected using reports. Each false-survival
indicator is conditionally ≤delta given all previous sites' reports.
Consequently E exp(F)≤exp((e-1) M delta). This gives
Pr[F>2M delta+H]≤exp(-H). Add K for stable positives and uncertain
sites. Abort if this deterministic survivor cap is exceeded.
In batch 2 choose errors α/(8M), costing
O(gamma^-2 (K+2M delta+H)(log(4+M)+H)).
The remaining fixed gate tests cost O(gamma^-2 H). The probability
of any of the four failures is at most alpha by the old union argument
and the new survivor bound. If H≤M, the total is
O(gamma^-2 M [log log(4+M)+H]): in particular H^2≤MH,
H log(4+M)≤C MH, and M delta log(4+M)≤M.
If H>M, simply fall back to the robust two-batch algorithm, with budget
O(gamma^-2 M[log(4+M)+H])=O(gamma^-2 MH).
This establishes high confidence without independent parallel runs
or a hidden extra round, including conditionally bounded errors.
