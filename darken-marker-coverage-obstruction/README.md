# Which intrinsic diffusivities can off-interface Kirkendall marker trajectories identify?

Author self-check. An ideal single-phase, one-dimensional, constant-molar-volume binary Darken diffusion couple on the full line, with exact monotone self-similar composition, passive markers, no void production and constitutive coefficients depending only on composition. This is not a claim about multiphase reaction fronts, nanoscale vacancy sinks, finite specimens or actual marker imaging. Primary precedents: [Darken's original equations](https://home.agh.edu.pl/~dabrowa/files/Darken---1948full.pdf), [the spatial bifurcation and marker-plane literature](https://doi.org/10.1016/S1359-6454(03)00614-1), [multi-foil displacement analysis](https://www.sciencedirect.com/science/article/pii/S135964540200188X), and [limitations from finite and vacancy-sink mechanisms](https://web.unideb.hu/zerdelyi/Pdfs/TSF_591_363.pdf). Off-interface markers and multiple Kirkendall planes are not new. The result is an exact coverage and **all standard nonzero-origin trajectory data** nullspace statement under a specified model, with positive intrinsic coefficients and identical composition even in the hidden region.

Let c be the B fraction, ξ=x/sqrt(t), c=f(ξ) with f′>0, D_*=(1−c)D_B+cD_A and Δ(c)=D_B−D_A. Composition data determine D_* along the sampled range through the standard interdiffusion equation, and do not constrain Δ directly. The lattice velocity is Δ(c)c_x in these sign conventions. For a marker at position X(t), define Y(s)=X(t)/sqrt(t), s=log t:
     
    Y′(s)=F(Y),    F(y)=Δ(f(y)) f′(y)−y/2.

Thus an observed trajectory gives Δ exactly at every visited y through (Y′+Y/2)/f′. Assume this autonomous field is locally Lipschitz and bounded after adding y/2, and that its zeros are finite and isolated. Let its extreme zeros be r_−≤r_+.

## Coverage and nullspace

A marker whose initial laboratory offset X(0) is positive has Y(s)→+∞ as s→−∞. Such a marker lies forever in (r_+,∞), because a locally Lipschitz autonomous flow cannot cross a zero. The full ideal trajectory sweeps that whole interval, approaching r_+ as s→∞. Analogously a negative-offset marker sweeps (−∞,r_−). Indeed F is positive on the left exterior and negative on the right exterior, and is −y/2 plus bounded at infinity. Each exterior orbit exists for all log times. Backwards on the positive branch it grows at least exponentially once sufficiently far out; integrating d log(Y)/ds=−1/2+O(1/Y) shows e^(s/2)Y converges to a finite strictly positive constant. Translation of log time realizes any positive initial offset. The negative case is symmetric in the sign argument. Consequently in a **single-plane** case r_−=r_+, two ideal trajectories, one from either side, determine Δ on the full open composition range by continuity. The traditional straight similarity branch at an interface zero gives only that zero's composition value.

If r_−<r_+, no nonzero-offset marker starting before annealing can sample the hidden open interval (r_−,r_+), regardless of how many such positions are used or how many times are imaged. A smooth small change to Δ in a subinterval strictly between zeros, preserving signs and zeros, changes neither the full composition trace, any exterior marker trajectory, nor any straight parabolic branch X=r sqrt(t). Thus the set of these ideal measurements does not determine the intrinsic coefficients there. This is not a restriction on all conceivable marker preparations starting at X(0)=0: the singular initial problem may allow nonstationary similarity trajectories between zeros with the same limiting X(0)=0, and they could provide information if individually prepared and sampled. A marker deliberately seeded at a positive time inside a hidden invariant interval can see part of it; physically changing initial conditions or using other diffusion data is a different experiment.

## Positive exact coefficient pair

Take D_*=1 and f(y)=[1+erf(y/2)]/2, so f′=exp(−y²/4)/(2√π). Let
     
    Δ_1(f(y))=4y (1−16y²)^2 for |y|<1/4, and zero outside.

For y>0 inside the band, F_1(y)/y=(2/√π) exp(−y²/4)(1−16y²)^2−1/2 is strictly decreasing. It is positive at y=1/8 and negative at 3/16 (simple rational exponential and π bounds suffice). Hence the zeros are −r,0,r with r∈(1/8,3/16); the middle plane is unstable in similarity time. Set Δ_2(f(y))=Δ_1(f(y))+η ψ(y) with a nonnegative nonzero smooth bump supported in (1/32,1/16), sup ψ≤1, and η=1/100. The zeros and signs are unchanged and both intrinsic laws
     
    D_A=1−(1−c)Δ_i,  D_B=1+c Δ_i

are strictly positive: the baseline |Δ|<1, and in the bump sector Δ≤1/4+1/100. The laws differ genuinely in the hidden region while satisfying all exact observational equivalences above. The marker arcs need not involve actual reactive phases for this mathematical obstruction to occur, but the coefficients here are synthetic.

Run `python3 check.py | cmp - replay.txt` for the positivity and root-bracket inequalities. This is neither a raw-data refit nor a claim that previously published multifoil inversions fail in regimes with a single accessible marker plane. The closest known multi-foil methods already use spatial displacement curves; the exact coverage limitation here is for the entire trajectory data class stated explicitly.
