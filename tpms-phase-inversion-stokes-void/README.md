# Phase-interchange symmetry tightens the Schwarz P, Schwarz D and Schoen G permeability bound

**Author-self-checked technical note; not independently reviewed.** This is an upper bound for the periodic no-slip Stokes model, not a viscosity experiment or a verified ordering of exact permeabilities. At half porosity, the exact phase-interchange maps in Torquato–Kim's Appendix A give a factor of two reduction in the **full-cell two-point void upper bound** they evaluate in equation (59) and Table 5. The proof uses the same established pore-only variational trial; no new variational principle is claimed. Earlier uses of the same symmetry deduction are not ruled out.

## 1. The halving rule

Normalize the cubic torus to unit side, viscosity to one, and unit pressure forcing to a constant vector $e$. Let $S$ be the solid, $Q$ the pore, $\chi_S$ the solid indicator with mean $1/2$, $g=2\chi_S-1$, and $f=(-\Delta)^{-1}g$ the periodic mean-zero Poisson solve. Let $P$ be periodic Helmholtz projection to mean-zero divergence-free fields, and put $U_e=P(fe)$. The trial $-U_e$ satisfies the Stokes momentum equation in the pore modulo pressure, not its wall data. Equivalently, for any admissible divergence-free no-slip velocity $u$ extended by zero into the solid,
$$
 \int e\cdot u=-\int_Q \nabla U_e:\nabla u.
$$
Indeed $g=-1$ on $Q$, $\int\nabla f\cdot\nabla u_i=\int g u_i$, and Helmholtz projection is orthogonal in periodic Dirichlet energy. The variational formula $\sup_u (2\int e\cdot u-\int|\nabla u|^2)=e^\mathsf T K e$ and Cauchy–Schwarz give
$$
 e^\mathsf T K e\ \le\ \int_Q|\nabla U_e|^2.
$$
This is the pore-only trial energy in [Torquato–Pham (2004), eqs. (20)–(24)](https://arxiv.org/pdf/cond-mat/0401131#page=5), which reviews the earlier Rubinstein–Torquato variational framework. The familiar two-point expression evaluates the relaxed **whole-period** trial energy.

If $\mathcal A(x)=Ox+b$ is a phase interchange with $O=I$ (translation) or $O=-I$ (point inversion), then $f(\mathcal A x)=-f(x)$. Helmholtz equivariance for these two isometries gives $U_e(\mathcal A x)=-U_e(x)$ for the **same** $e$: for $O=-I$ the two vector sign changes cancel in the transformation law apart from the phase sign. Thus the squared gradient norm agrees at phase-swapped points, implying 
$$
 e^\mathsf T K e\ \le\ \frac12\int_{\mathbb T^3}|\nabla U_e|^2.
$$
For a phase-interchanging orthogonal torus isometry more generally, the argument also works for the trace by summing over an orthonormal basis. The energy trace of the full-cell projected fields is $2 E_0$, where
$$
 E_0=\int_{\mathbb T^3}|\nabla f|^2
 =\sum_{k\ne0}\frac{|\widehat g(k)|^2}{4\pi^2|k|^2}.
$$
Indeed every nonzero Fourier Helmholtz projector has trace two. In a cubic symmetry case $k_{\mathrm{iso}}=\operatorname{tr}K/3$, so this is $k_{\mathrm{iso}}\le E_0/3$ rather than the usual full-cell void bound $2E_0/3$. A general side length $L$ inserts the usual factor $L^2$.

## 2. What this changes in the paper

[Appendix A, eqs. (66)–(68)](https://arxiv.org/html/2405.00057#A1) gives the exact interchanges: a translation by $(1/2,1/2,1/2)$ for P, by $(1/2,0,0)$ for D, and $x\mapsto-x+(0,1/2,0)$ for G in unit-cell coordinates. [§5.2, eq. (59) and Table 5](https://arxiv.org/html/2405.00057#S5.SS2) use the full-cell two-point Fourier sum. Hence:

| Exact model | Original printed full-cell bound | Half of the same printed number | Separate rationally checked upper |
|---|---:|---:|---:|
| Schwarz P | 0.012197 | 0.0060985 | < 0.006109 |
| Schoen G | 0.0065874 | 0.0032937 | Not independently recomputed |
| Schwarz D | 0.0043327 | 0.00216635 | < 0.002173 |

The middle column after halving inherits the original numerical evaluation and printed rounding. P/D in the last column instead use existing directed continuum Fourier enclosures plus a rigorous tail bound; the last column need not be numerically smaller than the middle. We do not halve the circular or square channel rows, whose required phase map is not used here. The statement compares upper bounds, not true permeability or their ordering, and is independent of the earlier formation factor correction.

## 3. Reproducible P and D numeric certificates

The exact P and D Fourier coefficient intervals come from the earlier fixed [Schwarz geometry certificate](https://github.com/SHIN09-git/microstructure-transport-limits/tree/91877b103f7c3cf88325a1271be1eccd775ee6fb/schwarz-exact-formation). The geometry is not a nodal approximation; its verified Fourier enclosures use the documented binary64 error model and exact Weierstrass charts. Its [proof audit](https://github.com/SHIN09-git/microstructure-transport-limits/blob/91877b103f7c3cf88325a1271be1eccd775ee6fb/schwarz-exact-formation/PROOF.md) also establishes the orbit symmetries and selection rules. D uses equal absolute real and imaginary components, so its squared modulus is twice the square of the enclosed real component. The present code does **not** recompute those integrals.

For both geometries $\|g\|_2^2=1$ exactly by $g= \pm1$. Of the not-enclosed possibly nonzero modes, the first squared wave number is 41 for P and 83 for D, verified by finite enumeration with the parity selection rules. Insert $1/N$ as a tail multiplier and for every enclosed mode add $(|k|^{-2}-1/N)|\hat g(k)|^2$; use the upper or lower directed square depending on the sign. This controls the **whole** spectrum with no numerical high-frequency truncation assumption. A rational alternating Machin enclosure supplies a lower bound on $\pi$.

Run **python3 check.py | cmp - replay.txt** and **sha256sum -c SHA256SUMS** in this directory. Python standard library is sufficient for the final arithmetic and mode enumeration, not for the separate earlier geometry checks. Keep assertions enabled.
