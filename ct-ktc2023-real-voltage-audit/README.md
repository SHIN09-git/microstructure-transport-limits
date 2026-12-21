# Experimental KTC 2023 voltages: a certified source-linearity floor and receiver bypass

Author-side reproducibility audit of public experimental data, not a new experiment and not an assessment of competition rankings. It uses all **21** full target scans and **one** shared water reference from [KTC 2023 v3](https://doi.org/10.5281/zenodo.10986692). The organizers' [paper](https://doi.org/10.3934/ammc.2024009) describes the tank, inclusions and challenge conditions. The public reference code already performs reference subtraction; the additions here are an exact consistency floor, a receiver-localized diagnostic, and a virtual bypass that can be tested on the same archive.

## Results in stored voltage units

- Pure water: least possible maximum read correction to **any fixed linear current-to-voltage map** is in **[0.11836628,0.11836629]**. Bypass of electrode 31 changes the floor to **[0.06165009,0.06165010]**.
- With the bypass chosen only from the water reference, the floor is smaller in all 21 raw and all 21 reference-differenced target scans. Certified bypass/original ratios are **0.40244–0.54014** raw and **0.14223–0.66931** differenced (conservatively rounded). The exact intervals for individual phantoms are in the replay.
- In the water-reference ordinary least-squares projection onto the complement of the recorded source span, differential rows 30 and 31 account for **61.21% of squared residual energy** and correlate at **−0.980017** across injections. Receiver direction 31 is the one-electrode direction explaining most residual energy among all 32. The result describes the pattern of incompatible readouts, not a verified fault at that physical electrode.
- All seven reference entries are copies of the same scan, not independent repetitions. No standard errors or instrument confidence limits are inferred from them.

## Recorded protocol and interpretable witness

Use the original binary MATLAB records; do not approximate by images or nominal current. In the full archive there are 32 electrodes, 76 current patterns and 31 adjacent voltage differences. Neighboring voltage channels are ordered within each excitation, as in the official KTCFwd.py lines 109–117 and main.py line 95. In the recorded protocol drives use only odd electrodes, with rank 15. Every source pattern is in the span of the 15 one-to-reference odd drives, and each of those 15 drives actually appears. If I denotes recorded currents, write I=S Q D where S stores the 15 star directions, Q has integer entries, and D is the diagonal matrix of the actual positive drive amplitudes. Under an arbitrary fixed linear map the observed differential voltages must have the form H Q D, with H a freely chosen response matrix. No positivity, reciprocity, inverse medium model or homogeneous-tank assumption is needed to rule out this entire larger model class at a uniform error tolerance.

A simple opposite-direction witness requires no fit: columns 20 and 32 drive the same distinct electrodes 9 and 1 with opposite signs. Channel 31 is between different read electrodes (31 and 32). If nominal amplitudes are A_j,A_k and recorded values y_j,y_k, at least one must be moved by at least |y_j/A_j+y_k/A_k|/(1/A_j+1/A_k) in maximum correction to satisfy that one reverse-drive relation. This gives the main water-reference number by itself. If voltage values are fixed and **only** the two relative current gains are allowed to change, at least **28.84%** relative current adjustment on one of those drives is needed for that relation. This is a conditional lower bound, not a claim about instrument current errors.

## What the bypass means

Replace voltage differences 30→31 and 31→32 by their half-sum, a normalized virtual 30→32 channel; preserve the other 29 reads. If each original difference could have arbitrary but bounded error δ, their half-sum has error at most the same δ. More precisely, the bypass fit is equivalent to allowing an arbitrary per-injection offset of receiver 31 in the original pair. For any two residuals r,s, min_b max(|r+b|,|s−b|)=|r+s|/2. It is a diagnostic branch, not a recommendation to exclude an electrode or a claim data were faulty.

This does not determine the entire receiver perturbation. For a candidate electrode direction h, an ideal reciprocal model U=R I+h aᵀ gives IᵀU−UᵀI=ξaᵀ−aξᵀ, ξ=Iᵀh. If ξ≠0, the perpendicular component of a is determined by that identity, but adding λξ to a and subtracting λ h hᵀ from R leaves all data identical. If ξ=0, this skew condition does not see the artifact. Similarly, in a fixed ordinary least-squares model, deleting only the source-cycle residual that is perpendicular to the model space leaves its fitted predictions unchanged. These statements are why consistency improvement does not by itself imply better reconstruction or tell us whether an electrode, circuit, or changing operating condition caused the residual.

## Exact verification and reuse

check.py obtains or reads the public archive, checks its MD5, and verifies the current/measurement pattern. SciPy HiGHS produces numerical primal and dual **candidates only**. Exact arithmetic converts the original binary MAT values into rationals; for differencing and the virtual bypass it operates on those exact values. Candidate primal responses are rounded and give an exact upper bound by explicit residual. The dual lower bound pays for every dual-feasibility defect: if T maps parameter h to recorded voltages and z is the proposed witness, then
```
delta >= ( |z^T y| - ||T^T z||_1 B ) / ||z||_1.
```
For any optimum no worse than the candidate upper bound, direct star excitations imply ||h||_infty ≤ B with B verified from observed values and the smallest recorded current amplitude. Thus the bounds need not assume exact LP duality or trust floating feasibility. Exactly checked enclosures are printed outward; reproduction on another solver version may show slightly different equally valid endpoints. The rounded headline and assertions are stable. No raw experiment data are redistributed here.

Run with Python, NumPy and SciPy: `python3 check.py` (downloads the 599,040-byte archive from Zenodo), or `python3 check.py /path/to/EvaluationData_full.zip`. replay.txt is one verified run. Do not interpret model error as the device's stochastic noise level or grade a reconstruction from these statistics.
