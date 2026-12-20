# Two localized thermal readouts identify the resistance pattern of an ideal ring

Author self-check and proposed information test, not a hardware or device-noise claim. In the [distributed third-harmonic model](../electrothermal-third-fifth-homometry/README.md), same autocorrelation gives identical full electrical third-harmonic data. An alternative linear intervention is independent small heat input at one **labeled** thermal point, with resistance monitored using negligible self-heating.

Let N sites have known A=hI+κΔ_N with periodic nearest-neighbor coupling, h,κ>0, common heat capacity C>0, with no additional hardware effects modeled. Let r be their unknown real positive reference resistances with a common known nonzero temperature coefficient α. Unit external heat at labeled site j gives the normalized linear thermal resistance response

    H_j(s)=r^T(A+Cs I)^(-1)e_j.

The measured resistance modulation carries the common α and source amplitude. If only α is unknown, the single common scale can be recovered given independent total isothermal resistance and the normalized mean-shell response; other spatial calibration uncertainties are not covered.

With unitary Fourier coefficients rhat_k=N^(-1/2) sum_n r_n exp(−2π i k n/N), set θ=2π/N. The paired shells at 1≤k<N/2 have distinct known thermal eigenvalues. Their numerator coefficient in H_j is 2 N^(-1/2) Re(rhat_k exp(iθ k j)). Real singleton mean and (for even N) Nyquist modes each give one component. Separate shell coefficients by rational interpolation at known eigenvalues, or by partial fractions from an exact curve.

Use ports at 0 and d. They identify both real components of each paired shell if and only if sin(2π k d/N)≠0 for every 1≤k<N/2. Port 0 gives Re rhat_k, and port d mixes Re cos−Im sin, allowing direct inversion. Adjacent ports work for every N; gcd(d,N)=1 suffices. If any listed sine vanishes, choose two distinct positive profiles by adding/subtracting a sufficiently small sine mode centered at the first port to a constant baseline. They give identical responses at both ports, identical mean and distributed V3, so labeled-pattern recovery fails. One port leaves at least reflection symmetry for generic profiles.

For m=floor(N/2)+1 shells, with known pole locations, ceil(m/2) distinct positive complex frequencies suffice per port (conjugates give twice as many roots); m real Laplace frequencies also suffice. The numerator of a rational difference over the known common denominator has degree at most m−1, proving exact uniqueness. Raw noise and closely spaced poles are not controlled by this count. The phase step alone amplifies residue errors by up to a constant times 1/|sin(θ k d)|, separate from the extrapolation/interpolation error. Local heat placement, thermal operator calibration and real-geometry performance are outside this model.

For the prior 12-site pair S={0,1,4,6}, T={0,1,3,7}, with r=1+χ and h=κ=C=1, even one anchored static heat input at site 0 separates them: H_0^S(0)=587/360 versus H_0^T(0)=593/360, despite identical complete distributed third harmonics. Run `python3 check.py | cmp - replay.txt`.
