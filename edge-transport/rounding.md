# When a cubic edge is cut or bridged: a two-parameter transport law

Research draft, not peer reviewed. This is an extension of [the cubic contact-scale theorem](README.md) at the frozen [5e6c4e3f snapshot](https://github.com/SHIN09-git/microstructure-transport-limits/tree/5e6c4e3fd74a0f11564da000aed51a20eb94d5e2), not of the five-port numerical ratios. We model a finite-radius change in the phase label near each alternating edge, not interfacial contact resistance or material-specific physics.

## The fabrication model and network prediction

Start from any fixed binary period-$L$ grid of cubic voxels with conductivities $1,\eta$, $0<\eta\le1$. Use the disjoint tapered tubes of outer radius $R(t)=\kappa\min(t,1-t)$, $\kappa=1/8$, around unit alternating edges as in the contact-scale theorem. In each such tube choose $0\le \lambda_j\le1$ and a **gap** (put all low phase) or **bridge** (put all high phase) for $r<\lambda_j R(t)$, leaving the rest unchanged. Radii and choices may be independent. The terms refer to cutting or connecting the two opposite *high* quadrants. Put $T_j=\log(1/\lambda_j)$, using $T_j=\infty$ if nothing is changed. Put $b_j=\eta$ in a gap and $b_j=1$ in a bridge.

Use $s=\pi/2,\ \epsilon=\sqrt\eta$ and
$$
 A_-=\frac{s}{2},\quad B_-=\frac{2\eta}{s(1+\eta/3)},\quad
 A_+=\frac{s}{2}(1+\eta/3),\quad B_+=\frac{2\eta}{s},\quad
 p=\frac{2\epsilon}{s\sqrt{1+\eta/3}},\quad \mu_\pm=\sqrt{A_\pm B_\pm}.
$$
Both quotients $B_\pm/A_\pm$ equal $p^2$. Let $\beta_{j,-}=b_j\sqrt3/2$ and $\beta_{j,+}=2b_j/\sqrt3$. Define
$$
 \alpha_{j,\pm}
 =\mu_\pm\frac{\beta_{j,\pm}+\mu_\pm\tanh(pT_j)}
                    {\mu_\pm+\beta_{j,\pm}\tanh(pT_j)}. \tag{1}
$$
There is no singular evaluation in this formula: for $T_j=0$ it is $\beta_{j,\pm}$, and for $T_j=\infty$ it is $\mu_\pm$ regardless of the label of the empty core.

**Uniform graph comparison.** Keep the face weights in the unmodified voxel graph, and now give alternating edge $j$ the weight $\alpha_{j,-}$. The resulting graph quadratic minimum $g_{\eta,\lambda}(e)$ satisfies
$$ c\,g_{\eta,\lambda}(e)\le k_{\eta,\lambda}(e)\le C\,g_{\eta,\lambda}(e) \tag{2} $$
with absolute positive constants for every period, contrast, direction, cut/bridge choice and $\lambda_j$. The graph is a bound up to constants, not the material equation. No estimation below uses a two-dimensional reciprocal identity.

**Fixed cell and high contrast.** Suppose no high face winding contributes in direction $e$, and at least one high face-or-edge winding does. Let $G_e(w)$ be the face-contracted minimum (3) of the contact theorem with weights $w_j$ on alternating edges; in particular $G(e)=G_e(\mathbf1)>0$. As $\eta\to0$ and all $\lambda_j\to0$, with no restriction on the rates relative to one another,
$$
 k_{\eta,\lambda}(e)\ \sim\ G_e(w),\qquad
 w_j=\epsilon\begin{cases}
       \tanh((4/\pi)\epsilon T_j),&\text{gap},\\
       \coth((4/\pi)\epsilon T_j),&\text{bridge}.
     \end{cases} \tag{3}
$$
An unchanged edge has weight $\epsilon$. The equivalence is for the entire weighted graph minimum, not the sum of the separately minimized edges. If $G(e)=0$, the same estimates instead yield $k_{\eta,\lambda}(e)=\Theta(\eta)$ for fixed nonzero $e$ and small $\eta$, using a face-and-edge-constant assignment. If a face winding contributes, (2) gives a positive lower scale independent of the alterations.

For a common $\lambda\downarrow0$ with $\epsilon T\to0$, (3) has the especially simple form
$$
\begin{split}
 k_{\rm gap}(e) &\sim \frac4\pi\,G(e)\,\eta\,\log(1/\lambda),\\
 k_{\rm bridge}(e) &\sim \frac\pi4\,G(e)\,\frac{1}{\log(1/\lambda)},\\
 \frac{k_{\rm bridge}}{k_{\rm gap}}
       &\sim \frac{\pi^2}{16\,\eta\,\log^2(1/\lambda)}.
\end{split} \tag{4}
$$
These three statements refer to all-gapped versus all-bridged versions of the same mask with $G(e)>0$ and no face winding in $e$. If $\epsilon T$ tends to a finite positive value both responses have order $\sqrt\eta$, but their coefficients differ by the factors in (3); if $\epsilon T\to\infty$ both recover $G(e)\sqrt\eta$. In particular a gap vanishing as a fixed power of $\eta$ does **not** preserve the ideal edge-contact asymptotics. These are joint limiting laws, not numerical manufacturing specifications at fixed $\eta$.

## 1. Transverse annulus with a finite inner admittance

Fix one edge and an axial position away from its endpoints. Use $\tau=\log(R(t)/r)$; the annulus is $0<\tau<T$. Define $v(\tau)$ as the difference of the two nominal high-sector means, including on the inner disk where the label may now be uniform. The radial/angular estimates of the contact-scale theorem, prior to taking the infinite-length boundary limit, give the lower functional
$$
 \int_0^T (A_-v'^2+B_-v^2)\,d\tau+\beta_- v(T)^2.
 \tag{5}
$$
Indeed the inner-disk inequality is exactly (6) there with all coefficients one, multiplied by $b_j$, giving $\sqrt3/2$ times that coefficient. No variation is imputed to the phase inside the disk. Minimize (5) at fixed $v(0)$, with the **finite Robin condition** $A_- v'(T)+\beta_-v(T)=0$. Solving the one-dimensional equation gives the minimum $\alpha_- v(0)^2$ of (1).

For upper trials use the same angular $f$ of the contact-scale theorem. In the annulus its mass and angular energy are $A_+,B_+$, and in a homogeneous disk they are $b_j(2s/3),b_j(2/s)$. Extend the radial amplitude from its inner boundary by the power $(r/(\lambda R(t)))^{\sqrt3/s}$, giving disk energy $\beta_+$ times the squared inner amplitude. In the annulus use the actual minimizer for $A_+,B_+,\beta_+$. Set $F(0)=1$ and use
$$
 F(\tau)=
 \frac{\cosh(p(T-\tau))+(\beta_+/\mu_+)\sinh(p(T-\tau))}
      {\cosh(pT)+(\beta_+/\mu_+)\sinh(pT)} . \tag{6}
$$
At $\lambda=0$ use $\exp(-p\tau)$; at $\lambda=1$ use the disk profile alone. The local potential $m+\Delta F f$ thus has transverse energy per unit edge-length $\alpha_+\Delta^2$ with the prescribed outside values. Solving (5) can also be checked without the quotient formula: the energy of the minimizer is $-A F'(0)F(0)$ by integration by parts, and any zero-outer-trace correction adds a nonnegative quadratic energy. Both signs have the same $p$; since each of $A_+,B_+,\beta_+$ is at most $4/3$ times its lower counterpart,
$$ \alpha_-\le\alpha_+\le \tfrac43\alpha_-,\qquad 0<\alpha_-\le1. \tag{7} $$

The axial charge from varying $R(t)$ is $\Delta^2 R'(t)^2$ times the radial part of the energy integrated with the factor $\exp(-2\tau)$. Hence it is at most $\kappa^2\alpha_+\Delta^2$ per unit length. There is also a sharper estimate
$$ E_{\rm axial}\le C(\alpha_+^2+\lambda^2\alpha_+)\Delta^2. \tag{8} $$
For the annulus, $F$ is positive, decreasing and convex, so $|F'|\le\alpha_+/A_+$ throughout; integrate against $\exp(-2\tau)$ there. In the core the weight is at most $\lambda^2$. These arguments still apply at the endpoint radii, and no jump term enters because the two traces at $\tau=T$ coincide.


## 2. Global bounds and the sharp leading term

For the lower inequality in (2), use the centre averages on the cube remnants $D$ of the contact-scale theorem (trim the outer radius $R$ at *all* edges). Each $D$ still has its nominal coefficient. The face estimate in §4 there works across both phases after multiplying by the smaller coefficient. For each alternating edge, use (15) there to compare the high-sector outer-arc mean difference with the difference of its two high centre averages, and apply (5). Since $\alpha_-\le1$, the trace costs are bounded by high remnant energies. A cube is charged only for its six faces and twelve edges. This proves the lower comparison by summing and taking the continuum infimum.

For the upper inequality, perform the same eight-octant extension and partition of unity. The spherical boundary data at $r=R$ and the angular filling are unchanged. Inside each tube replace (7) of the contact-scale theorem with (6) and the inner power above. Equation (7) here and the axial bound give local trial energy bounded by a multiple of $A_v+\eta B_v^{\flat}+\sum_{j\ni v}\alpha_{j,-}(z_{j,+}-z_{j,-})^2$. The same bound is valid for the blending term, with two points to check:

1. In an annular high sector, $|1-F(\tau)|\le \alpha_+\tau/A_+$; its squared-volume charge is $O(\alpha_+^2\Delta^2)$ since $\int_0^\infty\tau^2 e^{-2\tau}\,d\tau<\infty$. In low sectors the $O(\eta)$ weight pays the bounded oscillation.
2. In a **bridge core** newly high parts may be in a cube with nominal *low* value. Do not use that low value as the blending reference there. Use the same one of the two original high values for both endpoint stars. The squared discrepancy is at most $C(A_v+(z_+-z_-)^2)$. The core volume is $O(\lambda^2)$, which is at most an absolute multiple of $\alpha_-$ in a bridge. In fact dropping the angular energy from (5) gives $\alpha_-\ge (T/A_-+1/\beta_-)^{-1}$; multiply by $e^{-2T}$ and use $\beta_-=\sqrt3/2$ to get the required constant. There is no such new high part for a gap or for $\lambda=0$.

This pointwise change of reference is allowed because the weights sum gradient to zero. All tube points see only their two endpoint stars and those use the same lifted choice of reference. The trial remains affine-periodic and $H^1$ by the same trace matching as before. Summing proves the fixed-factor upper bound.

For the sharp limit, abbreviate $\alpha_{\max,\pm}=\max_j\alpha_{j,\pm}$ and $\lambda_{\max}=\max_j\lambda_j$, with maximum zero if there are no alternating edges. For no-face-winding $e$ the stronger estimates are
$$
 \frac{G_e(\alpha_-)}{1+C_L\alpha_{\max,-}}
 \ \le\ k_{\eta,\lambda}(e)\
 \le (1+C(\alpha_{\max,+}+\lambda_{\max}^2))\,G_e(\alpha_+)+ C_{L,e}\eta.
 \tag{9}
$$
The constants $C_L,C_{L,e}$ can depend on the fixed mask. The lower proof is (16) of the contact-scale theorem with each edge norm weighted by $\alpha_{j,-}$. Its error term is at most $\alpha_{\max,-}C_L E_{\rm free}$. Completing the square against $E_{\rm free}$ yields the denominator. For the upper proof, choose the minimizer in $G_e(\alpha_+)$, extend to the low cubes, and reuse the construction. The two endpoint stars now have the same $m,\Delta$ throughout each tube, so the entire field there equals the explicit tube trial, including in a bridge core. The gradient vanishes in high parts outside tubes. Charge the tube axial energy using (8) and use $O_{L,e}(\eta)$ for the exterior low energy.

One uniformity detail is needed: the last constant does **not** depend on the ratios between the different edge weights. After a face spanning forest fixes offsets, the reduced variables $x_v$ minimize $\sum_j w_j(x_{\mathrm{head}}-x_{\mathrm{tail}}+d_j)^2$, where the affine shifts $d_j$ are fixed linear functions of $e$. On each connected component choose the gauge so that one value is zero. Adjacent ordered values of a minimizer cannot have a gap greater than $\max_j |d_j|$: if so, sum the Euler equations over all nodes below that gap. Every crossing link has strictly signed current, and connectivity gives a crossing link. This contradicts zero net current. Thus the range is bounded by $(n-1)\max_j|d_j|$, with $n$ the number of reduced nodes, uniformly in the positive weights. It follows that the costs in the exterior construction remain bounded.

For $\eta\to0,\ T_j\to\infty$, use $\tanh x\ge x/(1+x)$ (from $e^{2x}\ge1+2x$), so
$$
 \frac{\epsilon}{\tanh(pT_j)}\le C(\epsilon+1/T_j)\longrightarrow0. \tag{10}
$$
For a gap, factor $\mu_\pm\tanh(pT_j)$ out of (1). The remaining factor is
$(1+\beta_\pm/(\mu_\pm\tanh(pT_j)))/(1+(\beta_\pm/\mu_\pm)\tanh(pT_j))=1+o(1)$ since $\beta_\pm/\mu_\pm=O(\epsilon)$.
For a bridge, factor $\mu_\pm\coth(pT_j)$ and use
$(\beta_\pm+\mu_\pm\tanh(pT_j))/(\beta_\pm+\mu_\pm/\tanh(pT_j))=1+o(1)$ by (10).
There are finitely many edges. Replacing $p$ by $4\epsilon/\pi$ changes these ratios by $1+O(\eta)$ uniformly in $T_j$, by monotonicity and concavity of $\tanh$ on the positive axis. Thus $G_e(\alpha_\pm)=(1+o(1))G_e(w)$, all $\alpha_{j,\pm}\to0$, and $\min_jw_j/\eta\to\infty$. When $G(e)>0$, $G_e(w)\ge(\min_jw_j)G(e)\gg\eta$, and (9) proves (3). When $G(e)=0$, using its zero-difference assignment directly in the upper proof gives the order-$\eta$ bound.

## 3. A small statistics distance is compatible with radically different contact behaviour

With common $\lambda$, the all-gap and all-bridge cells differ only in the inner tubes. Each tube has volume
$$
 \int_0^1 \pi\lambda^2R(t)^2dt=\frac{\pi\kappa^2\lambda^2}{12}.
$$
If the nominal mask has $M$ alternating lattice edges per cell, the two masks therefore differ on fraction $\pi\kappa^2 M\lambda^2/(12 L^3)$. For arbitrary real offsets and a common uniform origin, the union bound gives joint word total variation
$$
 D_K\le \frac{K\pi\kappa^2 M}{12L^3}\lambda^2. \tag{11}
$$
For the regular cubic checkerboard $M=3L^3,\ G(e)=2$ for unit $e$. Taking $\lambda=\eta$ in this particular model gives the ratio in (4) while $D_K=O(K\eta^2)$. The two edited masks as stated do **not** have equal phase volumes or matching face percolation; (11) is a disagreement upper bound, not equality. Both masks now have subvoxel interfaces, not binary labels on the original cubic lattice. Exact grid-deck reconstruction is therefore not implicated.

In particular, geometric uncertainty and a report tolerance are separate. Here vanishing geometric changes actually alter the material; (11) is an additional statement about what would be observed. A positive gap radius fixed while $\eta\downarrow0$ is not within the sharp joint-limit hypotheses. It instead gives order $\eta$ in no-face-winding directions by (2), while fixed bridge radii along a contributing edge network give a positive lower scale. Structured unequal gap sizes can be compared by (2) or monotonicity, without asserting that arbitrary randomly distributed manufacturing errors have the same influence.

**Related work.** Logarithmic corner rounding phenomena already appear in the 2D analysis of [Balagurov (1980), §3](https://jetp.ras.ru/cgi-bin/dn/e_052_04_0787.pdf); [Craster and Obnosov (2001)](https://doi.org/10.1063/1.1398336) give exact special checkerboards with separated phases. This note uses a specified 3D tapered-core geometry, an arbitrary-voxel contact network and a joint $\eta,\lambda$ limit for it. It is not a priority claim for logarithmic or square-root contacts, or a prediction for the actual gap morphology in manufactured conductors.
