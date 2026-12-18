# Uniformly close moderate-contrast calibration curves can separate at high contrast
Research draft, not peer reviewed. This generalizes [the explicit oblique complement calibration pair](complemented_oblique_calibration.md) in a different direction: not just matching finitely many exact data, but quantitative near-indistinguishability over a whole moderate-contrast experiment range in the **true finite-cell full tensor**, while matching any chosen finite calibration set exactly. The high target contrast grows as the moderate-contrast tolerance shrinks. It does not deny uniqueness of analytic continuation from exact continuum data, or claim an arbitrarily large discrepancy at one fixed unchanged target contrast.

## Statement and geometry

Fix a finite C_0>1 and m distinct c_i∈(1,C_0]. For every sufficiently small h>0 and desired ratio R>1, there are two finite periodic three-dimensional binary media such that
1. they are complementary and have exact half volume, hence identical complete all-real-offset two-point word laws;
2. every Cartesian coordinate-plane phase area function is exactly 1/2 in both;
3. their true effective tensors are identical at all the selected c_i, and their operator-norm difference throughout [1,C_0] is ≤C h^(m+1);
4. at a target c_* of order R/h, their Cartesian x ratio is at least R.
Here C and feasibility scales may depend on m,C_0 and the selected calibration points and correction-matrix inverse. The oblique covector multiplier M can be chosen depending only on R and the finite calibration parameters, not on h. The construction is not uniform in calibration number/contrast. It does not match exact tape profiles beyond those stated, percolation, true minimum cuts or experimental fabrication.

Use X=(M,1,1),Y=(0,1,−1) and the surjective torus map (U,V) as in the earlier proof. Its three coordinate-plane minors are −2,−M,M; its genuine 3D cell PDE reduces by full-fiber Haar averaging to the orthogonal rectangular in-plane PDE plus the invariant arithmetic axis. These arguments apply for any integer M≥1. Reduced coefficients are U-even nested horizontal-strip laminates and B is their actual pointwise phase complement after all retuning. Thus exact planar rotated duality gives K_{B,X}=η/K_{A,Y} and K_{B,Y}=η/K_{A,X}. The common invariant axis is arithmetic due exact half volume. These are the exact finite conductivity identities, not asymptotic approximations. All physical matrices diagonalize in the same frame (X,Y,Z), so an operator-norm calibration estimate follows from the component estimates in that frame.

## 1. Coalescing nodes and a uniform rational bound

Put λ(c)=(c−1)/(c+1), a(c)=λ(c)^2 and a_i=a(c_i). Introduce m+2 nodes q_j=jh, t_j=1−2q_j, z_j=t_j², j=0,…,m+1. Take h<1/[4(m+1)] to ensure all t_j≥1/2 and every node is distinct. Define
     Q(z)=∏_i(1−a_i z),   u_j=Q(z_j)/∏_{k≠j}(z_j−z_k),
     d_j=u_j/t_j,   W_h=∑_j |d_j|.
Since z_j−z_k=4(k−j)h[1−(j+k)h], every |d_j| is between positive constant multiples of h^(−m−1) with constants uniform for small h (m,C_0 and c_i fixed). In particular d_0>0 and d_0/W_h is bounded away from zero. A gets strip width |d_j|/W_h and local low fraction q_j for d_j>0, otherwise 1−q_j. B is its complementary local mask in each strip. Because ∑u_j=0 by the degree-(m+1) Lagrange coefficient identity, A's low mean is 1/2, and so is B's. A retains a positive q=0 through-high strip, and no q=1 strip. Every B local low fraction is at least h.

For h_c(q)=1/[1+(c−1)q], the ideal H_X difference is
     H_X(A,c)−H_X(B,c)
       = A(c)/W_h · a(c)∏_i[a(c)−a_i] / ∏_{j=0}^{m+1}[1−a(c)z_j],
     A(c)=4(c−1)/(c+1)^2.
Indeed h_c(q)−h_c(1−q)=A(c)t/(1−a(c)z). The weighted sum is the divided difference of Q(z)/(1−a z). For a>0 divide the numerator into the constant Q(1/a) and a polynomial multiple of (1−a z); the latter quotient has degree ≤m−1, hence vanishes in this divided difference. The order-(m+1) divided difference of 1/(1−a z) is a^(m+1)/∏_j(1−a z_j), by a one-step induction on the difference quotient. This gives the displayed formula; it also holds by continuity at c=1. In particular all m nominal calibration differences are exactly zero. Uniformly on [1,C_0] the quotient excluding 1/W_h is bounded by
     a(C_0)^(m+1)/(1−a(C_0))^(m+2)
using 0≤A(c)≤1. This proves explicit O(h^(m+1)) uniform ideal closeness, not just at the calibration points. The coalescing nodes are used for the construction, **not** for a correction inverse that could become ill-conditioned as h→0.

## 2. Exact finite retuning with a fixed inverse

Give both patterns a common positive-width mixture of m+1 additional complementary strip pairs (r_k,1−r_k), where 0<r_k<1/2 are distinct and fixed independent of h. Initially the widths within each pair are equal; the additional pairs have some prescribed total mass 0<γ<1, and all old strips are scaled by 1−γ. This preserves volume and scales all ideal differences; the q=0 width remains bounded below by a_* >0, independent of h. For small enough h the new B low fractions are still ≥h, since all added r_k are fixed positive.

Adjust A's widths within pair k by +Δ_k and −Δ_k and retain B as exact pointwise complement, using the same altered strip boundaries. For any z∈R^m set
     ∑_k Δ_k(1−2r_k)=0,   ∑_k Δ_k[h_{c_i}(r_k)−h_{c_i}(1−r_k)]=z_i .
The finite inverse is fixed independent of h: divide columns by 1−2r_k to obtain the basis 1 and the m rational kernels with distinct positive poles, then multiply by ∏(1−a_i z) to see a degree-m numerator tested at m+1 distinct nodes. Let C_inv be its sup norm from z to Δ. Set R_s=3m+4 (m+2 old plus 2m+2 additional strips) and E=4R_s/N. Choose integer N large enough that E≤h^(m+2), all old widths and adjusted new widths exceed 2/N for |z|∞≤E, and C_inv E is smaller than half each original new-strip width. Such N may for example be chosen larger than a fixed constant times h^(−m−2) after reducing the admissible h range; the fixed inverse and width lower bounds, not just the unnormalized growing d_j, are what justify this. Uniform positive lower bounds for the normalized old widths follow from the same products used above. No unresolved adjustability assumption about a cluster-node inverse is needed.

For either sample the actual finite X conductivity differs from its ideal sum by a nonnegative amount ≤4R_s/N, uniformly over c≥1 by the explicit line and patch-voltage argument of the earlier proof. Therefore the continuous map z minus half the actual calibration difference maps the cube |z|∞≤E into itself. As before, continuity in widths at each fixed η>0 follows from changed-area variational field comparisons. Brouwer gives one finite retune, with exact calibration equality at all c_i and with the true higher-contrast data following from the same fixed geometry. For any c∈[1,C_0], the change in ideal difference due to retuning is at most 2(m+1) C_inv E (each h-difference has magnitude≤1), and the true additional discrepancy is at most E. Thus the finite X discrepancy is at most C h^(m+1). Planar duality gives
     |K_{A,Y}−K_{B,Y}| = η |K_{A,X}−K_{B,X}| / (K_{A,X}K_{B,X})
                          ≤ C_0 |K_{A,X}−K_{B,X}|
using K_{A,X},K_{B,X}≥η. The invariant normal contribution is identical. This proves uniform full-tensor closeness in operator norm while retaining exact fits at specified calibration contrasts.

## 3. Target separation and relation to the precision parameter

The unretuned q=0 strip provides A with a fixed-area high straight X region and gives K_{A,X}≥a_*. B has an entire family of common low U slabs (centered opposite the original A-low residues), of total U fraction h. A voltage dropping only in them gives K_{B,X}≤1/(ch) for every c, independent of N and the adjusted widths. Thus the X ratio is ≥a_* c h. With e_x projections onto e_Y zero and onto the other axes of squared magnitudes M²/(M²+2) and 2/(M²+2), the Cartesian x ratio is at least
     a_* / [1/(c h)+2/M²].
Choosing c_*≥4R/(a_*h) and integer M≥sqrt(8R/a_*) suffices, and M is independent of h at fixed R. Equivalently one can prescribe calibration tolerance ε by choosing h comparable to ε^(1/(m+1)) (with the theorem's fixed constants), then move the target contrast as ε shrinks. At a fixed target c_* the argument does not give a nonvanishing gap as h shrinks indefinitely, so ordinary analytic uniqueness for exact data on a full contrast interval is not contradicted.

### Checked numerical illustration of the analytic family

Take m=3, calibration contrasts 2,4,10, h=1/1000, γ=1/50 and the fixed four paired correction values r=(1/20,3/20,5/20,8/20). Use N=10^16 and M=10000. The checker uses exact rational weights and the matrix-norm inverse bound from the public explicit oblique-pair proof. Its resulting uniform bound for the **whole tensor** across [1,10] is less than 10^-6, while exact full-tensor equality still holds at 2,4,10. The same actual matched pair has Cartesian x conductivity ratio rigorously above 5900 at c=10^8. The numbers are sufficient mathematical bounds; N is not a manufacturing prescription, and no exact corrected width vector is returned.

Run python3 -B clustered_calibration_hardness_check.py. The checker validates the algebraic uniform upper bound, the comparison volumes and widths, and target inequality; the existence of the finite retuned widths and proof of the geometric/pullback hypotheses are analytic.
