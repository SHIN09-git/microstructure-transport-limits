# Sharp constitutive budgets and an exact source-data check for cubic scaffold decoupling

Research note and author-side replay, not peer reviewed; no new experiments. Companion analysis of [Yarali et al. (2026), Nature Communications 17:9359](https://doi.org/10.1038/s41467-026-77121-y), especially [Table 4 and Methods equations 5–7](https://pmc.ncbi.nlm.nih.gov/articles/PMC13554147/). The input is the paper's [official Source Data ZIP](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77121-y/MediaObjects/41467_2026_77121_MOESM19_ESM.zip), not a new set of simulations. We do not modify the deposited data or contact the authors.

## 1. A constitutive budget before any geometry search

The [authors' Supplementary Note 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77121-y/MediaObjects/41467_2026_77121_MOESM1_ESM.docx) gives, in common cubic axes, Young's modulus E, shear modulus G=C44, Poisson ratio ν=C12/(C11+C12), and Zener ratio A=2C44/(C11−C12). Its E formula gives E=(C11−C12)(1+ν); hence 1+ν=EA/(2G). This identity is not new. The following exact cap and cost region applies it to the paper's max-normalized deviation D(x,y)=|x−y|/max(x,y) for positive descriptors.

For a specified increase from ν− to ν+, define T=log[(1+ν+)/(1+ν−)]. On aligned positive-definite cubic tensors, −1<ν<1/2. The cap vector η_E,η_A,η_G∈[0,1) is feasible exactly when

    T ≤ −log[(1−η_E)(1−η_A)(1−η_G)].

Necessity is the logarithmic identity: the signed contributions are log(E+/E−), log(A+/A−), and −log(G+/G−). The absolute value of each is at most −log(1−η_i). Sufficiency at the tensor level follows by choosing three nonnegative contributions summing to T inside these caps. Any E,A,G>0 obeying the identity at the chosen ν gives an SPD cubic tensor: set d=2G/A; then C12=νd/(1−2ν), C11=C12+d and C44=G, with C11+2C12=d(1+ν)/(1−2ν)>0. This does not provide realizations in a particular geometric scaffold family. With one common cap η, the minimum is 1−exp(−T/3). In particular strict ν−<−0.09 and ν+>0.09 cannot pass 5% even before geometric restrictions; the constitutive infimum is 5.8388766%.

For nonnegative weights on these three particular D descriptors, the sharp least weighted total, subject to the caps, is the minimum of Σ_i w_i[1−exp(−x_i)] over the vertices of {0≤x_i≤−log(1−η_i), Σ_i x_i=T}. Remove signed cancellation by setting negative contributions to zero and reducing positive ones to sum to T; this cannot increase any absolute magnitude. The objective is concave, so some vertex minimizes it. With equal caps and weights, fill capacities one at a time and use one remainder term. This is a constitutive baseline for the elastic component of a broader morphometric objective, not a lower bound on its average obtained without accounting for its denominator. Experimental uniaxial estimates and descriptors from differently oriented or noncubic tensors cannot be mixed into this identity.

## 2. What the 44,837-row computational design sweep can and cannot achieve

The authors' original experimental-design selection involves fabrication and additional ranking; our surrogate question is instead the exact minimum common cap for a sign-reversing pair in the public computational sheet, using their 0.09 cutoff. The workbook's reported numerical strings are interpreted as exact decimals for this problem, not exact PDE or experimental results. The strict groups have 2627 and 32956 rows. All rows satisfy normalized eA/[2g(1+ν)] within 4e−15 of 10/29.

| Constraints on non-target descriptors | Exact-data minimum common cap | Spreadsheet row pair |
|---|---:|---|
| E/E0, G/G0, A only | 6.8851887920% | 26068, 22286 |
| Seven non-target descriptors of Eq. 6: E/E0, G/G0, A, density, PS_B, tortuosity, specific surface | 19.3802816901% | 2996, 3319 |

The table separates the constitutive cost from the much larger additional geometric/design-sweep cost. That second cap is a lookup optimum for the reported samples; it does not rule out untested geometry, constrain the original experimental protocols, or contradict 20% feasibility at the authors' discrete assessed tolerance grid. No measured permeability cap is added. The authors report the same connectivity throughout the generated family; it is not an additional discriminator here.

Certificate: rescale each reported decimal column to integers by a common power of ten. For a candidate threshold P/Q, a coordinate passes precisely when Q·min(a,b) ≥ (Q−P)·max(a,b). For each negative row, exact binary search on sorted E restricts positive rows without loss; all retained pairs are tested in integer arithmetic. The listed row pair attains the threshold; all feasible pairs have equality in at least one descriptor, which excludes any smaller cap. There are no floating point decisions in the search, and every remaining pair has been considered, not just a nearest-neighbor subset.

## 3. An internal inconsistency in the printed density pair

Table 4 reports PS_B/H values 1.04 and 0.91 alongside 4.03% deviation. Even allowing each endpoint's nearest rounding by ±0.005, the smallest possible relative deviation exceeds 11.59%, and the largest is below 13.40%; thus display rounding cannot produce 4.03%. The uniquely matched source spreadsheet rows 35557 and 43978, found from the table caption's rounded geometric parameters, yield 12.0579493200% in PS_B under Eq. 5. They also yield 0.4625829534% rather than printed 0 for the small shear difference. The average recalculated from the raw seven nonconstant comparisons and equal connectivity, omitting target density and permeability like the printed average calculation, is 9.2577509546%. This is a source-based arithmetic re-evaluation of that pair, not a correction issued by the journal or an independent simulation. It does not reverse the claim that large density separation can coexist with substantially smaller changes in the listed descriptors.

## Reproduction

Download the official ZIP above without renaming fields or extracting/re-saving the spreadsheet; its SHA-256 is checked by the script. Install Python 3 and openpyxl, then run:

```sh
python3 check.py /path/to/41467_2026_77121_MOESM19_ESM.zip | cmp - replay.txt
```

The dataset is not redistributed here. The absolute percent displays round the exact-deviation computations; the replay reports exact positive rational caps as well.
