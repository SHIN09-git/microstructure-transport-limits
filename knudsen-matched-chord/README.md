# Matched volume and mean chord do not close connected cubic Knudsen transport

**Author-self-checked research note; not independently reviewed, not an experiment.** We construct two connected, cubic-symmetric periodic pores with identical porosity, wall area and exact mean chord length, and the same pore area on the inlet and outlet. Their *actual cosine-law* transmission probabilities can differ by an arbitrarily large factor, uniformly for slab thicknesses of any positive whole number of periods. Both transmit at every finite thickness. This establishes a general geometric limitation of a two-descriptor closure, not a result about the error distribution in a particular experimental material or random-sphere simulation.

**What is being extended.** [Qian, Wang and Elimelech, Nature Communications 17, 8719 (2026)](https://doi.org/10.1038/s41467-026-75656-8), [primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13490521/pdf/), use a barrier model and reduce it to porosity and mean chord length in Eqs. (5), (7)–(8); Eq. (9) additionally uses mean pore diameter. Their discussion specifies full statistical randomness/isotropy and notes the simplifications around connectivity, wall scattering and pore distributions. This note separates cubic isotropy of transport from a fully random geometric ensemble. The deterministically patterned specimen pair does not reproduce the authors' overlapping-random-sphere distribution, does not match their mean pore **diameter** descriptor, and does not contradict its empirical fit. Its new result is the exact connected matched-chord pair and the certified operational separation. The reversible cosine-law collision process and conductance tools themselves are classical; see [Comets–Popov–Schütz–Vachkovskaia, Eq. (2) and §3](https://arxiv.org/abs/1004.1206). In the last available CAS 2025 classification, this original journal (ISSN 2041-1723) is Zone 1 in the Comprehensive Journals major and Multidisciplinary Sciences minor ([WHU library listing](https://apps.lib.whu.edu.cn/topj/search.asp?cat=zk&ordertype=desc&page=0&q=&xk=122), [explicit 2025 entry](https://www.ais.cn/journal/database/8402)); this is a bibliographic fact, not any suggested rank or acceptance of the note.

## 1. Construction and theorem

At each site of \(\mathbb Z^3\) put an open cube chamber of side \(2a=1/2\). Join each positive-axis neighboring chamber by a centered circular tube, radius either \(R=1/8\) or \(0<r\le1/64\), with exposed length \(d=1-2a=1/2\). Include the open interface disks in the pore. Thus the wall is piecewise smooth with the ordinary Lipschitz rim corners. Both geometries have cubic period 2.
* In **S**, a bond parallel to the \(x\) axis is wide if its two transverse integer coordinates have equal parity. Use the same rule for the other axes.
* In **W**, an \(x\) bond from \(x=j\) to \(x=j+1\) is wide if \(j\) is even. Repeat cyclically for the other axes.

Cubic symmetry in S is about the integer origin; in W it is about \((1/2,1/2,1/2)\). In each axis there are four wide and four narrow bonds in a conventional cell, all strictly positive radii. Both pores are connected and wind in all three axes. In volume \(8\) their common pore volume and wall area are
\[
 V=8(2a)^3+12\pi d(R^2+r^2),\qquad
 S=48(2a)^2+24\pi\{d(R+r)-(R^2+r^2)\}.
\]
The subtraction removes the two circular holes per tube. In particular \(\phi=V/8\) and the exact isotropic mean chord \(4V/S\) agree. The usual Cauchy chord formula applies to the periodic cell, not a finite cell with artificial wall on its faces: the set of infinite free rays has zero phase-space measure, since almost every straight direction is dense in the torus and the solid has interior. Integrating the cosine-weighted wall emission along uninterrupted chords covers the phase-space volume. Nothing here asserts that other chord moments or the entire chord law match.

Cut the slab \(0\le x\le2N\) with transverse period 2, \(N\ge1\). The two open faces cut chamber centers and have common pore area \(4(2a)^2=1\). Launch uniformly on the inlet pore surface, with normalized cosine angular law into the slab; every later solid impact scatters by the same cosine law. Let \(\alpha\) be the probability of reaching the far open face before returning to the inlet. Then
\[
 \alpha_S\ge\frac{1}{24{,}576{,}000{,}000\pi N},
 \qquad 0<\alpha_W\le \frac{3000r^3}{N}.
\]
In particular \(r=10^{-6}\) gives \(\alpha_S/\alpha_W>4000\) for every \(N\), a deliberately conservative certificate on an ideal model geometry. The identical comparisons hold for either of the other coordinate cuts by permutations. No claim about the existence or numerical value of a bulk limiting diffusion coefficient is needed.

See [proof](PROOF.md) and run `python3 verify.py | cmp - REPLAY.txt` to reproduce the rational constants and bond counts. No transport simulations or a claim of practical minimum feature size are used.
