# Sharp affine-offset resolution without a minimum mean free path

Research draft, author self-checked; no independent review or experiment. This is a fixed-band deterministic noise result in the normalized weakly quasiballistic model of [Maznev, Johnson and Nelson](https://doi.org/10.1103/PhysRevB.84.195206), not a wavenumber-dependent calibration or a bound for the whole frequency axis.

Let Y(p)=b+F_g(p) on a fixed positive band with nonempty interior, where g=aρ is the conductivity-weighted path density on [0,1], a=∫g>0 is unknown and F_g uses the known kernel 3∫₀¹ t²/(1+pΛ²t²)dt. For a fixed L∞ bound on g when α=0, or a fixed C^{0,α} bound when 0<α≤1, the worst ambiguity in each of b and a under uniform noise ε is of order
     
     [log(1/ε)]^(-1-α).
     
The lower bound applies to any class containing a neighborhood of one positive constant density (and allowing offsets near zero and amplitudes near its mass). A positive density may extend to path zero; there is no atom at zero. This class interpolates between the lack of uniform stability for arbitrary concentrating atom-free densities and the positive-power bound when support is known to be separated from zero.

## Upper bound

View the difference of two candidate data curves as F_ν for ν=(b_1−b_2)δ₀+(g_1−g_2)dΛ. This signed measure has uniformly bounded variation (if offsets are not bounded a priori, agreement at any one measured point already bounds their difference). The analytic two-constants argument in the p plane, on a bounded domain with a measured subinterval slit and a small circle about zero strictly interior away from the slit, gives sup on that circle at most C ε^τ. Cauchy and the coefficient formula [p^j] F_ν=(-1)^j 3/(2j+3)∫Λ^(2j)dν give even-moment errors at most C ε^τ D^j for fixed D>1, including j=0.

Put u=arcsin Λ and define P_n(Λ)=[sin(nu)/(n sin u)]^4, continuously 1 at 0. This is an even polynomial of degree ≤4(n−1) in Λ: U_(n−1)(cos u)^4 is even in cos u and cos²u=1−Λ². Chebyshev's recurrence and finite binomial expansion give sum of absolute coefficients ≤Cⁿ. Also P_n≤min(1,(nΛ)^−4), by |sin(nu)|≤n|sin u| and the numerator bound; I_n=∫P_n dΛ lies between c/n and C/n. The lower follows on u≤1/(2n) from sin(nu)≥nu/2 and dΛ/du≥1/2. Choose fixed integer A large enough that I_An≤I_n/2. Then Q_n=(I_n P_An−I_An P_n)/(I_n−I_An) has Q_n(0)=1, ∫Q_n=0, and coefficients bounded exponentially in n. The elementary envelope split at Λ=1/n gives ∫ |Q_n|Λ^α dΛ≤C n^(−1−α). By subtracting g(0) for Hölder densities (or directly using the L∞ bound for α=0), |∫Q_n (g_1−g_2)|≤C n^(−1−α). Testing ν with Q_n yields the same bound for the offset plus C ε^τ D_1^n. Choose n proportional to log(1/ε) with small constant. The j=0 moment then gives the gain bound. A consistent candidate supported by the noise model attains this diameter rate; no demand is made that a numerical polynomial extrapolation is stable in finite precision without explicit precision control.

## Matching lower bound

Let R_n(u)=1+2∑_(j=1)^n cos(2ju), and r_n(Λ)=(2/π)(1−Λ²)^(3/2)R_n(arcsin Λ). For each polynomial P in Λ² of degree at most n−2,

     ∫₀¹ P(Λ²) r_n(Λ)dΛ = (2/π)∫₀^(π/2) cos⁴u P(sin²u) R_n(u)du = P(0).

The cosine polynomial before R_n has degree in cos(2u) at most n, and R_n evaluates every such polynomial at u=0 under the indicated pairing. In particular ∫ r_n=1. Bounds |R_n|≤1+2n and |R′_n|≤2n(n+1) show ‖r_n‖∞=O(n), ‖r′_n‖∞=O(n²); the cos³u factor compensates d u/dΛ=1/cos u all the way to the endpoint. Interpolating min(2‖r‖∞, ‖r′‖∞|x−y|) gives uniform C^{0,α} bound after scaling by n^(-1-α).

Take g_1=1,b_1=0 and g_2=1+δ r_n,b_2=−δ, for δ=c n^(-1-α) with c sufficiently small. Both densities stay positive and fit the stated prior, gain and offset differ by δ, and the signed data measure cancels all polynomials in Λ² through degree n−2. On the fixed p band the kernel is uniformly exponentially approximable by polynomials in x=Λ², since 3∫ t²/(1+px t²)dt has a fixed complex neighborhood of x∈[0,1] without poles for p≤p_max. This follows also by geometric expansion about x=1/2, with ratio ≤p_max/(2+p_max)<1. Total variation of the scaled signed discrepancy is bounded. Hence choosing n proportional to log(1/ε) with a sufficiently large constant makes the two curves compatible with the same ε-accurate record. The lower argument does not hold on the unbounded p axis; there an exact atom-free limit b is available to within ε.

Run: python3 check.py | cmp - replay.txt. The checker verifies the exact cosine reproducing moments, not the analytic-continuation step.