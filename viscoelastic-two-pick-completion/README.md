# Exact two-matrix passive completion for complex DMA data

Author self-check, not an experiment or novelty claim for Stieltjes interpolation. The two-Pick-matrix characterization is classical; see [Alpay–Bolotnikov–Dijksma, 1998](https://research.rug.nl/en/publications/on-the-nevanlinna-pick-interpolation-problem-for-generalized-stie/). This note makes its scalar relaxation implementation and exact endpoint interpretation explicit, gives a short constructive moment proof, and fixes the scope of the [two-point raw-epoxy screen](../viscoelastic-epoxy-passivity-audit/README.md). Both matrices matter; all pairwise submatrices can pass while the full data fail.

Assume n distinct positive angular frequencies, z_j=iω_j, and complex data c_j. For a complex vector h define the Hermitian matrix K(h)_jk=(h_j−conj h_k)/(z_j−conj z_k). Then the data are compatible with a passive finite response

    C(s)=C0+η∞ s+sum_a w_a s/(s+r_a),
    C0,η∞≥0, w_a,r_a>0,

if and only if K(c) and K(−c/z) are both positive semidefinite; the ratio −c/z is componentwise. Moreover there is a representation using at most n components **counting an endpoint spring and dashpot as components**. This includes the zero response (no components). The η∞ term is allowed; if pure relaxation with a bounded high-frequency plateau is required, saying “PSD, therefore the dashpot is zero” is not justified on the boundary.

## Elementary proof of equivalence

Set t=r/(1+r) using one consistent normalized frequency unit, l_j(t)=t+z_j(1−t), q(t)=product |l_j(t)|², and a_j(t)=product_(h≠j) l_h(t). Positive point r contributes to the data per unit of its weight as (1−t)/q times

    v_j(t) = ω_j²(1−t) product_(h≠j)|l_h(t)|²
             + i ω_j t product_(h≠j)|l_h(t)|².

The 2n real functions Re v_j, Im v_j form a basis of real polynomials of degree ≤2n−1. In the r coordinate they are degree 2n−1 homogenizations of even and odd interpolation polynomials, namely ω_j² product_(h≠j)(r²+ω_h²) and ω_j r product_(h≠j)(r²+ω_h²). Evaluation at r²=−ω_j² gives the independence separately in each parity. Homogenization preserves polynomial independence. Thus the data uniquely specify a linear functional Λ on this polynomial space by prescribing Λ(Re v_j)=Re c_j and Λ(Im v_j)=Im c_j. Physically allowed normalized weights are a nonnegative measure λ on [0,1]. An atom at t=0 is a spring with weight λ({0})q(0), and at t=1 is a dashpot with weight λ({1}); an interior weight λ_a translates back to w_a=λ_a q(t)/(1−t)>0.

The exact algebraic identities are

    K(c)_jk = Λ(t a_j conj a_k),
    K(−c/z)_jk = Λ((1−t) a_j conj a_k),

extending Λ complex linearly. To see these identities on the polynomial basis data, verify for evaluations c=v(t): the difference quotient for s/(s+r) is r/((z_j+r)(conj z_k+r)); the companion −(s/(s+r))/s gives the same kernel without its numerator r. Multiply by q(t)/(1−t), use r=t/(1−t), then extend continuously to t=0,1 and linearly to arbitrary Λ since data from evaluations span. The polynomials a_j form a complex basis of degree ≤n−1: evaluate at the distinct roots of the l_j, where all but a_j vanish. So the PSD conditions are exactly positivity of Λ on t|p|² and (1−t)|p|² for degree p≤n−1.

Every real polynomial P of degree ≤2n−1 which is nonnegative on [0,1] is a sum of those two types. An elementary proof: q_P(x)=(1+x²)^(2n−1) P(x²/(1+x²)) is an even globally nonnegative polynomial. Factor it over the complex numbers, split conjugate roots and take even multiplicity at real roots; this writes it as a sum of two real squares of degree ≤2n−1 (zero is trivial). Average the representation under x↦−x, writing each square as the sum of squares of its even and odd parts after averaging. Substitute x²=t/(1−t) back, which converts the squares to (1−t) times a degree-(n−1) square and t times another. Therefore Λ is nonnegative on every nonnegative polynomial of the required degree. The finite moment cone of nonnegative measures on [0,1] is closed: its unit-mass base is the compact convex hull of the curve (1,t,...,t^(2n−1)), and its first coordinate is mass. By finite-dimensional separation, Λ belongs to that cone, or a separating polynomial would contradict the established positivity. This proves existence and necessity, including semidefinite boundary cases, without a preset relaxation-rate grid.

For the n-component bound, if the measure already has ≤n points retain it. Otherwise its monic orthogonal polynomial of degree n exists and has n simple roots in (0,1): if it had fewer than n interior sign changes, multiply by the polynomial of those sign-change roots, contradicting orthogonality by the strictly signed product on a positive measure set. Quadrature on these n roots with the integrated Lagrange weights is exact through degree 2n−1: divide by that monic polynomial and integrate the remainder. Weights are strictly positive because that formula integrates each squared Lagrange basis polynomial exactly. This argument allows a spring/dashpot endpoint in small degenerate supports. If both matrices are strictly positive definite, an at-most-n-node representation cannot contain either endpoint because the corresponding localizer would lose a rank; all nodes can be taken interior.

## Consequences for applying this test

Known componentwise convex error boxes become an exact semidefinite feasibility problem in the possible s and l readings (linearity of the two matrices). It is not a grid-search approximation, or an assumption that errors are independent samples. The admissible box may be asymmetric or weighted; the model and independent scientific calibration of the box are distinct. A negative quadratic form is a verifiable certificate of incompatibility. Similarly to the two-point screen, none of this alone proves time–temperature superposition, fits real uncertainty, or assigns physical interpretation to a fitted atom. If one introduces a deterministic horizontal shift value across sweeps, all points after that shift can be combined with matching coordinates shared, but the search over an unknown shift is not a single SDP.

The exact script demonstrates a synthetic three-frequency case passing every pairwise determinant of both matrices, yet failing the full modulus matrix. Run `python3 check.py | cmp - replay.txt`.
