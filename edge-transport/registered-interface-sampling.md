# Sparse registered interface heights give a contrast-uniform tensor certificate

Research draft, not peer reviewed. A finite list of signed heights on an already registered, smooth reference surface gives a Loewner interval for the effective conductivity tensor, provided the actual interface is a single normal graph with a known second-derivative bound. These are local geometric height measurements, not whole-volume voxel-label queries, unlabeled radiographs, or measurements of conductivity. Their scope is entirely different from the unrestricted inverse problem. No image reconstruction, experimental dimensional calibration, or unknown-registration guarantee is asserted.

## Assumptions and measurements

The unit flat three-torus holds a reference two-phase partition, with compact, orientable C² boundary Σ (possibly disconnected), fixed phase labels and unit normal n. Assume the normal tube of radius ρ embeds, including across periodic seams, and the operator norm of the shape operator is at most 1/ρ. This is a reference-geometry prior, not inferred here. For example positive reach gives such a prior in the corresponding embedded Euclidean local geometry; for intrinsic reach and tangent geometry see [Boissonnat, Lieutier, Wintraecken](https://doi.org/10.4230/LIPIcs.SoCG.2018.10). Take ρ below the injectivity radius when using this local geometry. The actual labeled interface is the normal graph p + u(p)n(p), with |u|<ρ/2, and connected-side labels agree with those of the reference outside the collar. Within the collar the side is defined by the signed comparison t<u(p) with the fixed oriented normal convention. The intrinsic covariant Hessian norm of u is everywhere at most M, or equivalently for this argument the derivative of u along each unit speed geodesic is M-Lipschitz. We use no assumption of a smooth conductivity coefficient, only the smoothness prior on its phase boundary.

Probe signed height at one point q in each member of an intrinsic h-net of Σ. Such probes must find the registered normal crossing and include measurement error; let H be the greatest absolute height displayed, and ε a uniform error bound. If a smooth reference surrogate fitting recorded heights exists, one may instead use it as reference with its own known tube and derivative bounds; one cannot assume bounds on a fitted surface without checking them. The estimator needs the reference effective tensor once, not a PDE solve in the as-measured geometry. It certifies directional conductivities simultaneously and uses no value of the phase ratio to determine the error factor.

## From sampled heights to a normal graph distance and slope

Let D=H+ε+Mh²/2. Each component is closed and compact. At a maximum of |u|, its sign-adjusted gradient vanishes. An intrinsic geodesic from the maximum to a sampled point is of length at most h; along it Taylor's one-dimensional inequality gives |u(p)|≤H+ε+Mh²/2. For a point of slope g, start the unit speed geodesic in the gradient's direction. The change in u after time s is at least gs−Ms²/2 and at most 2D. Compactness permits that geodesic for all s. If M>0 and D>0, choose s=2√(D/M), giving g≤2√(MD). If either M or D is zero the slope vanishes, using arbitrarily long s when M=0. Set G=2√(MD).

## Near-identity transport of the energy

Use the normal-tube map in signed local coordinates
    F(p+t n(p)) = p+[t+χ(t)u(p)]n(p),
    χ(t)=(1−2|t|/ρ)_+ .
Let E=G+2D/ρ and require E<1. Outside the support F is identity, and t→t+χu is strictly increasing on each fiber. The map is a periodic bi-Lipschitz bijection respecting phase labels. Its derivative minus identity decomposes in the orthogonal tangential and normal spaces into:
- a tangential diagonal correction χu Dn (I+t Dn)^(-1), with norm at most D/ρ;
- a normal diagonal correction χ' u of magnitude at most 2D/ρ;
- one tangential-to-normal block χ (∇Σu)(I+t Dn)^(-1), bounded by G.

Indeed for |t|<ρ/2 the ratio χ(t)/(1−|t|/ρ)≤1, and outside the support the corrections vanish. The two diagonal pieces together have operator norm at most 2D/ρ; the third adds G. Thus each singular value of DF is in [1−E,1+E]. The local change of variables in the energy principle, with A the reference tensor and B the actual tensor, gives in dimension three
    (1−E)^2/(1+E) · A  ⪯  B  ⪯  (1+E)^2/(1−E) · A.
To see this directly, for any imposed mean e the quasiperiodic linear-plus-periodic potential remains in the same imposed-mean class under composition with F or its inverse (the lift differs from identity by a periodic map). The pointwise transformed scalar coefficient agrees by label, and the eigenvalues of det(DF) DF^(-1) DF^(-T) are s_j s_k / s_i. These lie in the stated scalar bounds for every positive local conductivity. Taking the infimum gives both inequalities, including for tensors that are not isotropic. The method needs no effective-medium approximation, no perturbation of an unknown minimizer in a small exceptional set, and no restriction on positive contrast.

## Illustrative calibration, with exact arithmetic

Use normalized ρ=0.05, M=20, h=0.001, H=0, ε=10^(-6). Then D=0.000011, E<0.03011. The exact factors give an upper endpoint below 1.095 times reference, lower endpoint above 0.913 times reference, and width multiplier below 1.2. Here H=0 is an explicit favorable observation scenario, not an assumption that actual displacement vanishes at probe points. If the period is 1 mm, the hypothetical dimensions are 50 µm tube radius, 1 µm probe spacing and 1 nm individual signed-height error. Other periods scale every stated length linearly and the dimensional Hessian bound inversely. Whether such registered height probes, second-derivative bounds or resolution are available must be checked in a real sample, and the required net can be dense along a complicated interface. The distinction is that sampling a registered interface scales in its dimension rather than querying the entire cell volume; no low absolute cost is promised. Computation: python3 -B registered_interface_sampling_check.py.
