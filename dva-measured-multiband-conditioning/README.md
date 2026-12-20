# Same-count public voltage replay: two informative windows beat one, but four arbitrary ones do not remove a finite alias

Author-side checked exact rational diagnostics on public source files; no independent review or new experiment. This tests an aspect of the [separated-window design](../dva-multiband-window-design/README.md) on the two reference tests used in the [central-window witness](../dva-published-voltage-window-witness/README.md). It does not refit the original formation study, compare two ages of the same cell, or infer true electrode capacity.

## Fixed comparison

Use the same voltage model and two fixed endpoint parameter tuples per case as the central witness. For each case take its original central-row count (27 for cell 106, 25 for cell 169), and allocate points as evenly as integer counts allow across the stated windows, nearest existing measured rows to each center. Compare centers (0.5), (0.25,0.75) and (0.2,0.4,0.6,0.8). Each separate group independently admits its own arbitrary affine baseline. Holding row count fixed is not holding fixed total charge traversal, elapsed time, measured widths or equipment cost.

For each candidate, compute the exact best maximum residual over affine terms separately in each window. To see why the check is exact, for strictly increasing observed t_i and raw candidate residuals r_i, an error budget ε admits an affine slope s iff all slope intervals [(r_j−r_i−2ε)/(t_j−t_i),(r_j−r_i+2ε)/(t_j−t_i)] intersect. This follows because the intercept intervals intersect iff every pair of detrended residuals differs by ≤2ε. Intervals on the line intersect iff every pair intersects, so the minimax error is the largest pairwise gap threshold in the checker. This computation allows *any* affine baseline in contrast to the fixed small nuisance submitted in the previous witness; the result here is a comparison of model feasibility rather than a physical drift prior.

Also compute the exact Jacobian at each nominal candidate with respect to the four normalized stoichiometry endpoints, project out the affine bases separately (least-squares projection used only for this infinitesimal diagnostic), and divide by square root of row count. Rational LDL/Sylvester tests bracket the smallest singular value by testing its Gram matrix minus σ² I. The middle value is a local sensitivity, not a global identification certificate.

## Result

* **106:** at 0.40 mV tolerance, both earlier central candidates are feasible. Under the 2-window split the nominal/alternative optimal residuals are 0.380591/0.530419 mV, so this particular alternative is excluded. Under the specified 4-window split the corresponding residuals are 0.139996/0.178067 mV, so both are feasible again.
* **169:** same common 0.40 mV threshold, two-window residuals 0.210940/0.533149 mV, four-window residuals 0.102316/0.189486 mV. The outcome repeats. The former central 0.21 mV threshold is not used for this comparison (the nominal two-window fit exceeds it slightly).
* Exact bounds show the two-window local worst-direction sensitivity improves over the central one by a factor greater than 7 in both tests. Even the four-window local sensitivity is larger than the central one, despite both *finite* alternative candidates surviving. This is why local rank/singular values or window count alone do not certify a finite practically useful design.

The 0.40 mV cut is a demonstrative residual threshold, not the cell's error floor. This result does not assert collapse of the full feasible parameter set in two windows. Run python3 check.py, or supply the directory containing the four public CSV files from the fixed commit; Git blob IDs precede exact arithmetic. No external raw data are redistributed.
