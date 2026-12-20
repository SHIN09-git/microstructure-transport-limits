# Sharp high-contrast activation ambiguity for isotropic ceramics at a fixed conductivity anchor

Author self-check; not a fit, fabrication or peer review. Upgrades the [isotropic spectral moment diagnostic](../arrhenius-isotropic-three-dimensional/README.md) to **asymptotic physical sharpness** in isotropic homogenized closure. Classical conductivity values for isotropic coated-disk/sphere assemblages are used ([Milton, Theory of Composites, Ch. 7](https://gwmilton.com/TheoryCompositesNOPRINT.pdf#page=138)); the new conclusion concerns activation sensitivity with both phase volume and effective conductivity fixed. The motivation is the known grain/activation ambiguity in [Heinz et al. (2021)](https://doi.org/10.1016/j.actamat.2021.116940). Here there are exactly two positive scalar phases and no void; local fixed Arrhenius barriers and thermal prefactors are independently specified. No statement about obtaining these geometries in a sintered alloy or ceramic.

## Theorem
In dimension d=2 or 3 normalize the high conductivity to a=1 and the low to r→0. Fix its volume p∈(0,1), and prescribe an isotropic effective conductivity k=k(r) satisfying r≪k≪1. With θ the low-phase energy fraction at this anchor, define
    L_p=1+d(1−p)/p,
    U_p=(d−1)(1−p)/(d−1+p)>0.
The infimum and supremum over isotropic geometries in closure satisfy
    θ_min ~ L_p r/k,       1−θ_max ~ k/U_p.
These are the correct constants, not just exponents. In particular two truly isotropic geometries at the **same** phase volume and **same** anchor effective conductivity can give activation slopes approaching the two opposite microscopic barriers as r→0. Each geometry is fixed for the local derivative at its own anchor; the sequence of extremizing geometries may depend on r and the specified k(r). Both extrema concern the intermediate range, not an extension to k comparable to r or to 1.

## Necessary spectral bounds give these constants
Use h=1−r, Y=(1−ht)⁻¹, with normalized representation F(h)=k as in the companion. Then M=k/r, N=1−h(1−p), B=E_λ[(1−ht)²], and ρ has moments m₁=N/B, m₂=1/B, m₃=M/B. Its interval is [1,u] with u=1/r. Under the isotropic first sum rule,
    B→B₀=p(d−1+p)/d,
    m₁→p/B₀, m₂→1/B₀, m₃→∞, and m₃/u=k/B→0.
The normalized derivative is θ=(1−r² B m₄/k)/h. The minimum fourth moment over the anchor spectral constraints equals
    m₄,min = m₂² + (m₃−m₁m₂)²/(m₂−m₁²),
since this is the squared projection of Y² on span{1,Y} and the Gaussian two-node quadrature from the companion attains equality in that relaxation. It is asymptotic to m₃²/(m₂−m₁²), so
    1−θ ≥ (1+o(1)) k/[B₀(m₂,lim−m₁,lim²)] = (1+o(1)) k/U_p
using r≪k. For the maximum fourth moment use the Lobatto upper from the companion at endpoints 1,u and interior t with
    t=[−m₃+(1+u)m₂−u m₁]/[−m₂+(1+u)m₁−u] → (m₂,lim−m₁,lim)/(m₁,lim−1)=d/p.
Expanding the zero of the monic quartic (Y−1)(Y−u)(Y−t)² at the optimizing law gives
    (u m₃−m₄,max)/u → (1+2t₀)m₂,lim−(2t₀+t₀²)m₁,lim+t₀²
                       = L_p/B₀.
For this expansion all terms proportional to m₃/u vanish since k→0, while m₁,m₂ are bounded. Since r²B u m₃/k=1 exactly, this yields θ≥(1+o(1)) L_p r/k. The necessary part uses only a valid moment relaxation; the attainability below is independent.

## Isotropic realizations match the bounds at leading order
For isotropic coated inclusions in dimension d=2 or 3, with matrix coefficient m and core coefficient c at core fraction q, use the classical formula
    C(m,c;q)= m [c+(d−1)m+(d−1)q(c−m)]/[c+(d−1)m−q(c−m)].
Use the two classical isotropic composites of the original phases with volume p:
    A(r)=C(r,1;1−p) ~ L_p r,
    B(r)=C(1,r;p) → U_p.
They satisfy θ_A=∂log A/∂log r=1+O(r) and θ_B=O(r). Make two further isotropic coated assemblages on a much coarser scale: matrix A with cores B, and matrix B with cores A. Both have original low-phase volume p because both constituent homogenized materials have the same p. At each anchor small r, choose the respective coarse q∈(0,1) to give C=k. This is possible since A<k<B for small r and the formula runs monotonically from matrix to core as q goes from zero to one. The required q tends to one in each design: with A matrix, any q uniformly below one gives C=O(A), while with B matrix and q uniformly below one the effective response stays bounded away from zero.

For a fixed q the core sensitivity at ratio s=c/m is
    ∂log C(m,c;q)/∂log c = s d² q/(N D),
where N=s[1+(d−1)q]+(d−1)(1−q), D=s(1−q)+(d−1+q). At the first design's anchor s=B/A→∞, N~d s, N/D=k/A, so the core-B sensitivity is ∼k/B. Therefore the total sensitivity of C to the original r is θ_A(1−η_B)+θ_B η_B and 1−θ∼k/U_p (since O(r)=o(k)). At the other design s=A/B→0, D~d, N/D=k/B, so the core-A sensitivity is ∼A/k. There θ=θ_B(1−η_A)+θ_A η_A gives θ∼L_p r/k (since O(r)=o(r/k)). In both derivatives **q is held fixed** at the geometry tuned to the anchor; differentiating its tuning would erase the physical quantity. Isotropic coated constituents can be nested through separated scales. Their directional/effective sensitivity convergence at positive coefficients follows from concavity of each effective response as a function of positive phase coefficients, pointwise homogenized convergence, and differentiability of the nested formula, exactly as in the fixed-volume laminate note. Thus the realizations match the necessary first terms without assuming general isotropic spectral measure realizability.

## Replay
python3 check.py checks the exact limiting constants and representative rational anchors (d=2,3) with both positive coarse-volume solutions and limiting sensitivity inequalities. Printed values and iteration are not the proof.
