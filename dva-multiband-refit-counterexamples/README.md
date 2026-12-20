# Rejecting one alternative does not identify the electrode after refitting

Author-side checked rational replay on the same published data, no experiment, independent review or priority claim. The [same-count multiband calculation](../dva-measured-multiband-conditioning/README.md) shows that two selected windows can reject one specific central-window alternative while improving a local Jacobian. This stronger negative check asks whether distinctly re-fitted alternatives still exist. They do in both published tests. Thus the earlier local gain is not a finite, globally identifying experiment.

Keep the exact same 27 and 25 raw points, split around the same 25% and 75% normalized-charge centers, and the same published electrode references and PCHIP composition. Allow separate affine baselines per band with explicit |offset|≤3 mV and |slope|≤60 mV per entire normalized charge span. These chosen bounds are assumptions for the arithmetic test, not instrument guarantees. Search was exploratory constrained numerical fitting; the **claimed witnesses** are then checked wholly as rational numbers on the measured samples, not asserted globally optimal. Both models use physically admissible normalized electrode paths and one common parameter tuple across their two windows.

* **106:** two re-fitted candidates agree to within **0.405 mV** of all 27 measurements, yet their negative-electrode accessible-capacity proxies differ by **more than 38%**.
* **169:** likewise both fit to within **0.405 mV** of all 25 measurements, while the proxies differ by **more than 34%**.

The tolerance is deliberately slightly larger than the previous illustrative 0.40 mV cut; this version does not claim these rounded witnesses at the exact smaller threshold. These are feasible parameter pairs given a specified baseline uncertainty, not a posterior, device noise floor, true physical capacity or proof no better collection scheme works. This cleanly separates eliminating a specific alternative, improving local condition, and shrinking the global feasible set.

Run python3 check.py, or provide a directory with the four original public CSV files. The checker validates exact Git blob hashes from the fixed source commit, computes exact rational interpolants and finite residuals, and does not redistribute the data.
