# Finite-budget high-frequency sampling is controlled by the reciprocal-frequency sum

Author-side checked analytical extension, not independent review, experiment or priority claim. Use the [unbounded moment class](../stack-pressure-unbounded-integer-double-log-resolution/README.md): λ≥a>0, no upper rate cutoff, a fixed p>1 moment bound with slack, nonzero bounded multiplier. Let a strategy select at most m **diagonal** curvature harmonics, possibly deterministically adaptive, from the integer grid; each scalar observation has absolute error ε. The sharp W₁ resolution (up to the fixed small-count/large-error saturation) is

    Θ(1 / [1+log(1+min(m, log(1/ε)))]) .

For ε=0 the inner minimum is m: even noiseless deterministic adaptive sampling has a 1/log m floor in this class. This is not a lower bound on arbitrary multiline measurements of raw waveforms for the count part. The earlier all-frequency noise lower still applies to raw quadratic waveform measurements.

## Adaptive count lower

Choose a common transformed baseline probability on λ≥a, concentrated mostly at a and carrying a small positive density in x=√(λ²−a²), with an algebraic envelope and sufficiently many finite moments. Fix any deterministic strategy and run its transcript on this baseline with known fixed curvature and exact answers; record the distinct w_j=√(a²+ω_j²) actually queried. For a real shift β∈[1,2], set

    G_β(w)=w² (1+w)^−d exp(−βw) b_a(w) ∏_(j queried)(w_j−w)/(w_j+w),

with d large enough for the moment prior. As in the previous signed Poisson construction, its boundary real part divided by a²+x² determines a signed λ law σ_β. Its mass and all the recorded harmonic responses are zero. The signed density magnitude is bounded by a single fixed algebraic envelope independently of the nodes and β because the boundary factors have unit modulus. Thus fixed small additions ±σ_β to the common baseline remain admissible probability laws with matching transcript (by induction in the query history), and their physical spectra exist by the reweighting result. The baseline's density can be chosen once, before the strategy is run.

For x on a fixed interval away from zero, the signed densities are of the form A(x) cos[θ(x)+γ(x)−βx], with A smooth strictly positive there, γ a fixed smooth phase, and |θ'|≤2S, S=Σ_(j queried)1/w_j. Average cos² over β∈[1,2]. Its minimum over the starting phase is ≥1/2−|sin x|/(2x)>0, uniformly on the fixed interval. Therefore some β makes the cutoff-weighted square integral ≥c>0. Choose the squared-rate Lipschitz witness proportional to this same cosine times a smooth cutoff and divided by 1+S; its derivative in t=a²+x² is bounded uniformly. The resulting positive pairing proves W₁ separation ≥c/(1+S). For at most m distinct integer harmonics S≤C log(1+m). This proves the count lower even for noiseless adaptive schedules without requiring the phase derivative to be large.

## Upper and a thinned-grid extension

Apply the earlier finite Blaschke interpolation and smoothing upper with N the smaller of m and a small multiple of log(1/ε), querying only the initial N harmonics. For noiseless data the interpolation correction vanishes and N=m is permitted. Combine with the full-harmonic noise lower. These are deterministic observation counts, not acquisition times or nonlinear model-query costs.

More generally take the predetermined thinned sequence of harmonic indices ceil[n(log(n+e))^α], with α in [0,1], and let S(N)=Σ_(j≤N) 1/√(a²+ω_j²). The corresponding rate is Θ(1/[1+S(min(m,c log(1/ε)))]), with the c factor irrelevant to asymptotic order. In particular S(N) is of order (log N)^(1−α) for α<1 and log log N for α=1, so the barely identifying α=1 schedule has a third logarithm in the ε-only rate. This is a comparison for the specified family, not a universal quantitative claim for arbitrary sequences whose reciprocal sum diverges.

For this extension, the above deterministic count proof still gives the lower S(m). The first-N zeros, exp(−w) damping construction in the earlier note hides all remaining data when w_N≥C log(1/ε), yielding an S(N) lower of the stated order because log N is still comparable to log log(1/ε). The interpolation denominators cost at most exp(CN) as before: for this sequence |w_i−w_j|/(w_i+w_j)≥c|i−j|/(i+j), from monotonic n(log(n+e))^α, splitting comparable versus separated indices and absorbing the bounded ceiling errors. For the upper smoothing estimate, replace the prior observation radius N^1/2 by exp(β S(N)), β small. The reciprocal sum omitted by discarding nodes with w_j below C(exp(β S(N))+η) is at most a fixed fraction of S(N): for α=0 choose β small; for α>0 it is o(S(N)) by harmonic integral comparison. The Blaschke estimate then gives exp(−cη S(N)) on this line segment. Integrating over it and controlling the moment tails gives exp(−c' S(N)) Poisson-density error, using fixed sufficiently large η. The same Fourier deconvolution and smoothing argument with cutoff proportional to S(N) proves the upper. Uniform constants may depend on α, the moment prior and a; no finite high-range grid fit is assumed.

Run python3 check.py and compare stdout with replay.txt for exact finite reciprocal sums and a damping-phase lower illustration.
