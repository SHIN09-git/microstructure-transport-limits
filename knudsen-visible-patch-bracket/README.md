# A finite Knudsen transmission bracket from certified visible patches and one scalar measurement

**Author-self-checked analytic stage; no independent review or laboratory demonstration.** Given a registered smooth chamber and a lower bound on its wall reach, a graph of certified mutually visible patches gives a deterministic lower bound on the true two-port Lambert capacity. A single type of scalar, independently sampled flight observation gives an upper bound with a nonasymptotic confidence guarantee. The deterministic lower approximation converges with a certified geometric error proportional to patch diameter. The upper estimator does not require estimating an entire transfer matrix, independent trajectories through many collisions, or simulating until a molecule exits. It does need calibrated independent uniform-wall cosine launches and the absolute patch labels, so it is not available from the anonymous flight laws matched in the [counterexample](../knudsen-finite-flight-histories/README.md). Checking signed distances, labels and geometry is separate work, not counted as a single image read. Capacities, rather than relative probabilities for arbitrarily tiny ports, are what is bracketed.

Classical area-lumped view factors for radiative cavities and the reversible Knudsen kernel are established tools, e.g. [Johnson's method summarized in Abaqus](https://ceae-server.colorado.edu/v2016/books/stm/ch02s11ath47.html), [Comets–Popov–Schütz–Vachkovskaia](https://arxiv.org/abs/1004.1206). The lower/upper roles, the shadow-aware absolute convergence certificate and the single scalar check below are the result here, not a claim to have invented surface discretization. The treatment is for bounded \(C^2\) chambers with marked inlet/outlet patches and reach at least \(\rho\), not raw pixel boundaries.

## 1. Guaranteed lower and upper bounds

Let \(\Sigma\) be the wall including the two marked ports, \(S=|\Sigma|\), and \(K\) the actual symmetric cosine kernel relative to surface area. Use any finite wall partition \(\Gamma_i\) respecting port labels with known areas \(S_i\) and diameter at most \(h\rho\), where \(h\le10^{-8}\) is the dimensionless mesh radius used for the conservative explicit bound. A coarser mesh is still valid for the certified graph lower and sampled upper, just not this error rate with the given constant.

For any certified pointwise lower kernel value \(l_{ij}\ge0\) on a pair of cells, use the symmetric graph edge \(w_{ij}=l_{ij}S_iS_j\), zero on unexamined or uncertified pairs. Set the same-port and diagonal terms to zero when computing energies if desired (the dense convergence scheme below leaves all small-diagonal blocks at zero by design). Let \(G_L\) be the finite graph capacity with the port nodes set to 0 or 1, and \(f_L\) its minimizer, which can be clamped to \([0,1]\). Define \(f_L(x)\) by that node value on its patch. The continuous chamber capacity \(G\) satisfies
\[
                       G_L\le G\le {\cal E}(f_L).
                       \tag{1}
\]
The first follows by taking wall-cell means of any continuous-kernel admissible potential and applying Jensen to each product patch using \(K\ge l_{ij}\). The second is its variational admissibility. Discrete components containing neither port can be assigned any minimizing constant.

For the upper estimate, sample \(X\) uniformly on all marked wall and \(Y\) as its first cosine-law hit (yes, wall samples on ports are emitted into the chamber in this auxiliary one-step measurement). One bounded scalar \(Z=(f_L(X)-f_L(Y))^2\in[0,1]\) satisfies \(\mathbb E Z=2{\cal E}(f_L)/S\). If \(m\) independent launches of this form have mean \(\bar Z\), then
\[
 G\le \frac S2\left[\bar Z+\sqrt{\frac{\log(1/\alpha)}{2m}}\right]
 \quad\text{with probability at least }1-\alpha .
 \tag{2}
\]
Use an independent validation set after selecting or fitting \(f_L\). Errors in actual wall or launch registration are not included in Hoeffding's bound; an independently certified wall perturbation can be charged using the [normal-graph stability bound](../knudsen-positive-wall-stability/README.md). The inlet-conditioned transmission is \(G/|I|\) when the true entrance area is known. These are bounds in terms of actual cosine-law flights, not prescribed graph transitions substituted for the real dynamics.

## 2. A finite visible-block procedure with deterministic error

Rescale \(\rho=1\). Let \(x_i,x_j\) be reference points of cells, \(\ell=|x_i-x_j|\), and \(a_0,b_0\) their incidence cosines clipped below at zero. Use this symmetric procedure:
1. Require \(\ell\ge100\sqrt h\) and \(a_0,b_0\ge100\sqrt h\). Reject otherwise.
2. On the central ray trimmed at distance \(s_0=10\sqrt h\) from each endpoint, sample signed inward distance at intervals at most \(h\), including its endpoints. Each returned interval has width at most \(h\) and contains the true signed distance. Require every lower endpoint to be at least \(6h\); reject otherwise.
3. On a certified pair use
\[
 l_{ij}=\frac{(a_0-20h)_+(b_0-20h)_+}{\pi(\ell+2h)^2}.
 \tag{3}
\]
In original units divide this density by \(\rho^2\); all coordinate lengths in the test were divided by \(\rho\).

The procedure uses only finitely many signed-distance certificates for each candidate ray. It is deliberately conservative and does not claim linear total query cost when every candidate pair is tested. Nevertheless, including **all** blocks it certifies gives the deterministic convergence
\[
            0\le {\cal E}(f_L)-G_L\le 10^5 S h,\qquad
            0\le G-G_L\le 10^5 S h.
            \tag{4}
\]
Keeping a sparse chosen subset is allowed, but (4) then also needs the omitted mass accounted for, or a small measured upper-minus-lower width from (2).

## 3. Analytic proof of the convergence and the visibility test

At reach one the signed-distance Hessian is bounded by 2 in the quarter tube; the normal obeys the rolling-ball bound \(|n_x\cdot(y-x)|\le|y-x|^2/2\). For distances up to \(1/4\), the intrinsic reach metric bound gives \(|n_x-n_y|\le2|x-y|\) ([Boissonnat–Lieutier–Wintraecken](https://doi.org/10.1007/s41468-019-00029-8)). Also \(|\Sigma\cap B(x,s)|\le10\pi s^2\) for \(s\le1/4\): the embedded halfwidth-\(s\) normal tube of that patch lies in \(B(x,2s)\) and has volume at least \(2s(1-s)^2\) times its area. Then \(K\le1/(4\pi)\) for such close pairs by the two incidence bounds.

**Incidences within a block.** Whenever the true pair distance \(r=|x-y|\ge10h\), the incidence cosine changes by at most \(20h\) when moving both endpoints within their cells. For \(r\le1/4\), write \(e_x=x_i-x\), \(e_y=x_j-y\), each at most \(h\). Projection differences satisfy
\[
 |n_x\cdot(e_y-e_x)|\le h^2+2rh,\qquad
 |(n_{x_i}-n_x)\cdot(x_j-x_i)|\le 2h(r+2h).
\]
The first uses the two rolling-ball residuals at \(x,y\) and the \(2r\) normal difference. Divide by \(\ell\ge0.8r\) and include \(|r-\ell|\le2h\) times the original chord projection bound; the total is below \(20h\). For \(r\ge1/4\) use directly \(2h\) normal difference at each endpoint and at most \(4h/r\) change of direction. Apply the same at the other endpoint and clip below zero. Thus (3) is a valid lower density if all pairs are visible. The middle signed-distance samples and their 1-Lipschitz margin ensure the entire paired middle segment is inside (a point moves at most \(h\) at the same fractional arclength, and the sample gaps cost at most \(h\)). Near the endpoints the true inward cosines are at least \(100\sqrt h-20h\). Their endpoint arcs have length at most \(11\sqrt h\), so signed-distance Taylor \(d(x+sv)\ge s(n_x\cdot v)-s^2\) puts them inside as well. All block pairs are therefore visible.

**Mass of rejected-but-visible flights.** Discard true visible flights with \(r\le200\sqrt h\); their oriented collision mass is at most \(10^5 Sh\) by the area and density bounds. Discard true start or end incidence cosine below \(200\sqrt h\); their combined measure is at most \(80000 Sh\), since Lambert angular fraction below \(u\) is \(u^2\), and endpoint measures are reversible. Every remaining true visible pair passes the center length and incidence requirements. If it fails the middle signed-distance test, some actual center sample has depth at most \(7h\), so the corresponding actual ray point is at depth at most \(8h\). Meanwhile the actual trimmed ends at distances between \(9\sqrt h\) and \(11\sqrt h\) are deeper than \(10h\) by the \(200\sqrt h\) incidence and Taylor. The actual ray must re-enter the inner surface at depth \(10h\), with derivative nonpositive and with at least \(9\sqrt h\) remaining arclength. If its derivative magnitude \(a\) exceeded \(10\sqrt h\), then at additional distance \(20h/a\le2\sqrt h\) signed-distance Taylor would give depth at most \(10h-20h+4h<0\), impossible for actual visibility. Hence re-entry is grazing at this offset. Project each such actual flight to one qualifying crossing of the offset surface: ray reversal finds one preceding physical wall, so the projection is injective and preserves cosine-weighted conormal flux. Offset area is at most \(2S\), and the angular weight of both grazing signs \(|\cos|\le10\sqrt h\) is at most \(200h\). This charges at most \(400Sh\), even if there are multiple geometric shadows or crossings.

**Mass lost inside certified blocks.** For actual cosines \(a,b\) and length \(r\) in a certified block, each lower cosine in (3) differs from its true counterpart by at most \(40h\). Also \(r\le\ell+2h\le r+4h\). Thus
\[
          0\le K-l_{ij}\le {40h(a+b)\over\pi r^2}+{8h\over r}K .
\]
For true visible pairs at fixed source, \(b\,d\sigma_y/r^2\) is the solid angle of visible endpoints and integrates to at most \(2\pi\); the \(a\) term is reversed. This charges at most \(160Sh\). Near pairs give \(\int_{r\le1/4}r^{-1}d\sigma_y\le10\pi\) by dyadic shells and the reach area bound, so their \(\int K/r\) is at most \(2.5\) per source; the far contribution is at most 4 by row mass. This charges a further \(52Sh\). Altogether the kernel mass deficit is at most \(180612Sh\), and the energy difference for any common \([0,1]\)-valued patch trial is at most half of that. In particular it gives (4). This proof treats unknown long shadow switches via grazing flux, not a false smoothness assumption about the visibility indicator itself.

The same construction is compatible with visibility lower bounds from independent geometric analysis, exact patch probabilities, or a certified enclosing geometry. Aperture area alone does not suffice for this lower bound, and there is no promise of practical accuracy with conservative \(h\) and constants.

Run `python3 verify.py | cmp - REPLAY.txt` for the constant-budget arithmetic and an exact four-patch spherical graph example.
