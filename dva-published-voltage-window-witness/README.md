# A narrow-window voltage ambiguity on two published NMC/graphite reference tests

Author-side checked arithmetic on external public measurements; no independent review, new experiment, sensor-error claim or reinterpretation of the original formation study. This illustrates the [narrow-window theorem](../dva-window-minimax-expansion/README.md), though the theorem is for smooth local references and this witness uses actual finite samples and piecewise cubic interpolation.

## Data and model

Four published text files from [Cui et al. formation-analysis, fixed commit](https://github.com/cx26/formation-analysis/tree/2bc23139f1da21a8472328cbbddb6ea195ec771f/data/dvf_data) provide the positive and negative aligned half-cell references and two full-cell C/20 discharge tests 106 and 169. These are treated separately, not as two ages of one cell. The script reads author's named columns, retaining every original full-cell row within central 45–55% of measured discharge-capacity span, with q orientation compatible with the original code (reverse discharge capacity to make q increase with charging). Apply the author's reference axis flip to the positive-electrode curve. Interpolate reference voltages with exact rational PCHIP, not the original paper's entire weighted fitting procedure. Use V(t)=U_p((1−t)(1−c)+t d)−U_n((1−t)a+t(1−b)) + o + s(t−1/2), t the normalized full measured charge-axis fraction, and the same fitted-accessible capacity proxy P_n=Q_span/(1−a−b).

## Finite measured-window witnesses

For *each* cell the checker verifies two explicit admissible parameter tuples on every retained raw measured voltage, computing all PCHIP coefficients and evaluations as exact fractions from the published decimal strings. Each uses an independent affine nuisance with |o|<2.1 mV and |s|<54 mV per full normalized charge span (therefore its varying part is <2.7 mV across either half of the 10% window). This is an illustrative baseline uncertainty, not a calibrated instrumental or contact bound.

* **106:** 27 retained readings; each candidate's maximum residual is below **0.40 mV**, yet their fitted-accessible negative-electrode capacity proxies differ by **more than 15%**.
* **169:** 25 retained readings; each maximum residual is below **0.21 mV**, with negative-electrode capacity proxies differing by **more than 14.5%**.

These exact feasibility witnesses do not supply global optima, uncertainty intervals, true electrode capacity, time-dependent aging, or a failure of the original full-window/wider multi-input analysis. They establish that finite narrow-window voltages under the specified baseline freedom cannot exclude either candidate. Unknown reference-curve uncertainties were not used to widen this witness. A mechanically independent, absolutely interpretable second channel is a possible follow-up; no paired dilation dataset was used in this calculation.

Run python3 check.py with ordinary public internet access, or give a directory containing the four original CSV files as its only argument for offline replay. The script authenticates input Git blob IDs against the stated fixed commit before calculation. It uses only Python standard library, redistributes no source data, and emits replay.txt.
