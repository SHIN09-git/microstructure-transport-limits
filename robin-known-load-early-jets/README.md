# One uniformly loaded slab: four short-time terms separate asymmetric exchange

Author self-check, not an experiment or peer review. Complements the [unknown-loading four-thickness theorem](../robin-four-thickness-optimal/README.md). Related experiment: [conductivity relaxation using a small oxygen-pressure step](https://www.sciencedirect.com/science/article/pii/S0167273800005543) and [plane-sheet exchange relaxation](https://www.sciencedirect.com/science/article/pii/S095522192200824X). Here the initial concentration perturbation is independently known to be uniform, through-thickness diffusivity is constant, and both face exchanges are linear. The observable is normalized residual mass (or a calibrated linear proxy); the short-time ideal step and instrumental dynamics must not be confused with a real pressure/temperature switching transient.

## Exact result
For one slab of thickness L and arbitrary finite positive D,h_-,h_+, the four leading nonconstant short-time mass coefficients, at orders t,t^(3/2),t²,t^(5/2), determine D and the unordered face constants. The first three cannot always do so, even under this known loading. This is a count of mass expansion terms, not a minimum number of finite-time observations for every design.

Write S=√D, x_±=S h_±, P_j=x_-^j+x_+^j. The expansion is
    M(t)=1− (S P₁/L)t
           + (4 S P₂/(3 L√π))t^(3/2)
           − (S P₃/(2 L))t²
           + (8 S P₄/(15 L√π))t^(5/2) + O(t³).
Take the implied K_j=S P_j and the normalized ratios m_j=K_j/K₁ for j=2,3,4. Let p=x_-+x_+, q=x_-x_+. Then
    q=p(p−m₂)/2,    m₃=p(3m₂−p)/2,
    m₄=p(m₃−m₂²)+m₂m₃.
The variance m₃−m₂² is the variance of x on the two point values x_± with weights x_±/(x_-+x_+), hence is strictly positive unless the faces are equal. When positive, the last equation gives p linearly; recover q, find the two roots of z²−pz+q, and recover S=K₁/p. At equality x_±=m₂ and p=2m₂. Then D=S² and h_±=x_±/S, with no possible face labels from mass alone. A first-three-coefficient collision is m₂=1,m₃=35/32, p=5/4 or 7/4; both give positive distinct roots because q=p(p−1)/2>0 and p²−4q=p(2−p)>0. Set S=1/p for each, so all share K₁=1 and K₂,K₃; the fourth differs. In degrees not corresponding to this early Robin expansion the statement makes no inverse assertion.

## Why the early expansion holds without a formal decoupling assumption

Normalize the initial concentration to 1. On a half-line with boundary −∂_n u=h u, the surface concentration from uniform loading is exp(D h² t) erfc(h√(Dt)); it follows, for example, by solving the scalar half-line Laplace resolvent U(0,s)=1/[s+ h√(D s)] and inverting (or by the standard Robin heat kernel). The influence of the opposite face on that half-line trace is exponentially small on a finite slab. Concretely, on [0,L] subtract the half-line solution with its wall at position zero from the full slab solution. Their difference w starts from zero, satisfies homogeneous Robin at 0 and has |w(L,t)|≤1 since both original solutions lie in [0,1]. Compare both ±w to
    erfc((L−x)/(2√(Dt)))+erfc((L+x)/(2√(Dt))).
This solves the heat equation, starts at zero on the interval interior, is ≥1 at L, and has zero derivative at 0 with nonnegative Robin residual. The maximum principle bounds the error at face 0 by 2 erfc(L/(2√Dt)); the other face follows by reflection. Expand exp(z²)erfc(z)=1−2z/√π+z²−4z³/(3√π)+O(z⁴), substitute z=x_i√t, use −M'(t)=D(h_-u(0,t)+h_+u(L,t))/L, and integrate. This gives the stated coefficients, with no need to assume that a finite slab is literally two independent half spaces. At vanishing thickness in a simultaneous limit the uniform small-time range changes; L is fixed here.

## One sufficient finite-read error bound
On compact positive parameters, with L fixed and known uniform loading, the mass remainder constant is uniform. Use four reads t,2t,3t,4t with bounded absolute error ε. The corresponding coefficient matrix for exponents 1,3/2,2,5/2 becomes an ordinary Vandermonde after dividing each i-th row by i and writing the powers of √i, with the t powers separate. Thus fitted coefficients have error at most C[(ε/t^(5/2))+t^(1/2)] from noise and model Taylor remainder. Choose t proportional to ε^(1/3) to give O(ε^(1/6)) for the four K_j coefficients in the ideal oracle.

The moment inverse to p,q,S is Lipschitz on compact positive parameter sets including equal faces; using the explicit ratio formula dividing by m₃−m₂² at equality would misleadingly suggest a singularity in these symmetric variables. At fixed m₂, derivative of m₃ in p is (3m₂−2p)/2. Where it vanishes, p=3m₂/2, m₃−m₂²=m₂²/8>0, and the derivative of m₄ in p is then nonzero. Hence the (p,m₂) map into (m₂,m₃,m₄) is an injective immersion, with uniformly local inverse and compact separation. Recovering the split x_± involves the square root of the discriminant, so a uniform O(ε^(1/12)) individual-face bound follows from this estimator, and away from equality it gives O(ε^(1/6)). These are sufficient rates, not claimed minimax or backed by detector specs. Nonuniform unknown loading, unresolved initial switching, surface saturation, electronic signal delays and short-time noise correlations are different models.

## Reproduce
python3 check.py: first-three exact rational alias, fourth-term separation, recovery and the symmetric-rank alternative. The half-line comparison and sample error establish the actual results.
