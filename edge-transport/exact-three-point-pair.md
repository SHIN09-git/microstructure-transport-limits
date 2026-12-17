# Exactly identical three-point laws, different three-dimensional conductivity scales

Research draft, not peer reviewed. An explicit binary \(4^3\) continuum voxel pair with phase fraction \(1/2\). The oriented phase-word distributions agree **exactly** for up to three samples at any real spatial offsets. Nevertheless in the x direction one medium has \(k_A(e_x)\ge1/8\) for every \(0<\eta\le1\), while the other has \(k_B(e_x)=2\sqrt\eta+O(\eta)\) as \(\eta\to0\). Their fourth-order laws differ. The x-direction relative ambiguity diverges at least as \(1/(16\sqrt\eta)\) to leading order; this is not a guarantee at a specified finite contrast and not a measurement.

## Masks and exact continuous agreement

Use these binary xy slices, written y-row then increasing x:
\[
 A_0=\begin{pmatrix}1&0&0&1\\0&1&0&1\\0&0&1&1\\0&0&0&0\end{pmatrix},\quad
 B_0=\begin{pmatrix}0&1&1&1\\1&0&0&0\\1&0&0&0\\1&0&0&0\end{pmatrix}.
\]
In the bottom layers \(z=0,1\) use these labels, and in \(z=2,3\) use their complements. Extend with cubic period four. Both patterns are half high. In signed phase variables \(F=2\chi-1\) a pattern is a product \(U(x,y)V(z)\), where \(V=1\) on the first two layers and \(-1\) on the others. For the two xy slices the exact high–high count tables at each integer shift, in y-row and x-column order, are identical:
\[
 \begin{pmatrix}6&2&2&2\\2&2&2&2\\2&2&2&2\\2&2&2&2\end{pmatrix}.
\]
Equivalently their signed correlations agree, since the marginals agree. This also proves equality for every real transverse translation: splitting the common fractional origin in its voxel, the correlation is the bilinear interpolation of the four integer counts surrounding that translation. The full signed two-point correlation factors into this common transverse correlation and the same axial one.

Translation in z by two changes both signed fields to their negations. Therefore every odd signed product expectation vanishes (for arbitrary offsets), in particular the one- and three-factor expectations. The binary joint law of any triple is recovered by expanding its word indicator as a product of \((1\pm F_i)/2\): the only other terms are the zeroth and second moments, already equal. This proof is continuous and uses no rotation or reflection average. For four coplanar points at offsets \(0,e_y,e_x,e_x+e_y\), the probabilities of all high are \(4/64\) and \(8/64\), proving sharpness of the represented order.

## Continuum transport and exact reduced graph

In \(A\), y-row 3 is all low in the first slice and all high in its complement, so \(y\in(3,4)\), \(z\in(2,4)\) gives a rectangular prism high through the full x circle. The Cauchy–Schwarz bound along every tube line with imposed potential increment four gives \(k_A(e_x)\ge1/8\) for the continuum cell problem.

In \(B\), the two distinct face components of the first slice are:
an interior horizontal triple in y-row 0 at x=1,2,3, and a vertical triple at x=0 in rows 1,2,3. In the complementary slice their two face components likewise have no contributing x winding (the exact lifted certificate below checks all coordinates). The two layer types share no high cell across a layer interface, hence in 3D the high face graph has four components and **no coordinate winding**. The alternating-edge links do wind; its \(e_x\) edge energy is exactly 2. To make that coefficient transparent, choose the component root coordinates \((0,0,2),(0,1,0),(1,0,0),(1,1,2)\) in this order with affine face offsets from a proper lift. In the reduced graph the x-jumps \(0,-4\) for each unordered pair appear with these multiplicities:

| Pair | count at 0 | count at −4 |
|---|---:|---:|
| 0,1 | 4 | 0 |
| 0,2 | 2 | 2 |
| 0,3 | 4 | 4 |
| 1,2 | 4 | 4 |
| 1,3 | 6 | 6 |
| 2,3 | 12 | 0 |

The uniform pair means are attained simultaneously by component potentials \((0,0,2,2)\), so each double population contributes variance \(4\) times its count. Summing gives raw energy \(128\), divided by period volume \(64\). Exact graph enumeration and a separate stationary linear solve both return 2. The [fixed-mask sharp cubic-edge law](README.md) therefore gives the claimed \(2\sqrt\eta+O(\eta)\) for the continuum conductivity, not an approximate ODE or inversion of a full PDE. There is no assumption of 3D duality. Both patterns may be tiled to a side divisible by four, including 128 or 256, without altering the coefficient, by periodic minimizer averaging; this is a repeated pattern, not a new independent supercell contrast certificate.

## Scope and reproducibility

The original high and low phases are not asserted to be globally connected. This pair differs in its face-winding information and is **not** a matched-minimum-cut result. Classical nonuniqueness of triple correlations has its own literature (e.g. [Keleti–Kolountzakis](https://arxiv.org/abs/math/0603415)); here the point is the explicit transport-scale separation with the entire oriented phase-word law, not a priority claim. This does not contradict variational three-point bounds or the empirically good predictions in specific ensembles: it is a deterministic example outside any such narrower guarantee.

Run `python3 -B exact_three_point_check.py`, with the existing `contact_graph.py`. It verifies all discrete full three-word tables (all 64² oriented pairs of offsets), the fourth-order witness, and the exact reduced coefficient. The continuous equality follows from the interpolation and phase-inversion arguments above.
