# Composition tails: direct velocity and marker-position observations have opposite logarithmic corrections

Author self-check. Same ideal constant-molar-volume Darken binary diffusion couple as the [marker coverage theorem](../darken-marker-coverage-obstruction/README.md); here D_*=1 and the exact error-function composition profile is known. Work near one extreme composition, on an accessible exterior branch. This is not an error law for actual EPMA, vacancy sources/sinks, a finite couple or rare-atom probes. The nearest prior [multi-foil displacement analysis](https://www.sciencedirect.com/science/article/pii/S135964540200188X) already motivates converting displacement fields to velocity. The distinction below is an information/stability calculation for two explicit ideal readouts, not a claim that a real experiment independently measures those fields with the same noise.

Write y=x/sqrt(t), p=1−f(y) (so p↓0 as y→+∞), w(p)=f′(y(p)), and g(p)=Δ(f(y(p))). Assume g has a uniformly bounded C^β envelope on a fixed small tail interval [0,p_*] (β>0 in the Hölder sense), with compatible global bounded intrinsic coefficients. Choose p_* small enough that F(y)=−y/2+w(p)g(p) is strictly negative with |2wg/y|≤1/2 there. Error norms use the normalized variables and exact f. The optimal conditional sup-norm errors up to the endpoint p=0 differ:
     
    full direct normalized marker velocity V=w g with uniform absolute noise ε:
        [ε / sqrt(log(1/ε))]^(β/(β+1));
    full normalized single-time marker-position versus initial-offset map U,
    with uniform absolute position noise ε:
        [ε sqrt(log(1/ε))]^(β/(β+1)).

These are asymptotic orders, not confidence intervals. They apply to continuous ideal traces; the [finite interior measurement budget](../darken-marker-sharp-noise-budget/README.md) is a separate result.

## Tail scale and velocity readout

For x=y/2≥1, p=(1/√π)∫_x^∞ exp(−u²)du and w=exp(−x²)/(2√π). Integration by parts and a monotone bound on the remainder give
     
    x p ≤ w ≤ (x+1/(2x))p,     x asymptotic in order to sqrt(log(1/p)).

Truncate calibration at p=h. On [h,p_*] division by w gives error ≤C ε/[h sqrt(log(1/h))]. To fill [0,h], use fixed-degree one-sided polynomial extrapolation from a fixed number of nodes at p=h,2h,…; the Hölder bias is O(h^β), with bounded leverage because the nodes scale together. Balance h^(β+1) sqrt(log(1/h))≈ε. For the matching lower bound perturb g by a bump of width h and height h^β supported inside [h,2h]. The weighted V change is O(h^(β+1) sqrt(log(1/h))) while endpoint-near parameter error is order h^β. The bump can leave the exact endpoint value and all jets there unchanged.

## Marker positions: a weighted primitive in composition

Let η be the normalized initial position of the marker currently at y in a fixed-time snapshot. The autonomous log-time flow gives d log η/dy=−1/(2F(y)). Thus if L(y)=log(η(y)/y),
     
    L(y)=−∫_y^∞ 2V(z)/[z(z−2V(z))] dz.

The integration constant uses the exact initial offset: η/y→1 at +∞, by bounded V and asymptotic −y/2 drift. In the tail η/y is bounded above and below and η′ is bounded above and below uniformly. A sup error ε in U=η^(−1) therefore implies |ΔL(y)|≤C ε/y on the tail (fix a margin at its lower-y end). In the tail composition variable the exact difference equation is
     
    d(L_1−L_2)/dp =
      −2(g_1−g_2)/{ y(p)^2 [1−2w g_1/y][1−2w g_2/y] }.

In particular the multiplier has fixed sign and size comparable to 1/y² even if g_i are not small in an interior norm (the tail condition still holds).

To quantify the upper bound, let M=max |g_1−g_2| over the target tail. The difference has uniform C^β norm. Around a maximum absolute value there is a one-sided or two-sided interval, of length ℓ comparable to M^(1/β), on which the difference has one sign and magnitude at least M/2. For β≤1 use the Hölder bound; for β>1 first use the derivative interpolation inequality ||g′||≤C M^(1−1/β) on the fixed target interval (Taylor finite differences with step M^(1/β), including at boundaries). Choose a subinterval of comparable length with p≥cℓ and endpoints comparable in p (the case nearest p=0 uses points of order ℓ). Its y values are comparable and have maximum ≤C sqrt(log(1/ℓ)). Integrate the exact sign equation there. The change is bounded below by c Mℓ / y_max² and above by Cε/y_min from the position error. Hence Mℓ≤Cε sqrt(log(1/ℓ)). Solving this inequality gives the claimed position rate. This argument does not differentiate an uncertain composition measurement.

For sharpness take baseline g=0 and a compact bump of width h and height h^β in p∈[h,2h]. The active y-values are of order Y=sqrt(log(1/h)). The weighted primitive changes by at most C h^(β+1)/Y², both inside the window and at all smaller positive y. At larger y it is unchanged. Multiplying by y to turn the log-label difference into position gives uniform normalized marker-position discrepancy ≤C h^(β+1)/Y. On any bounded y before the tail it only gives the smaller shift O(h^(β+1)/Y²), while zero and opposite-side markers are unchanged. The normalized position map and its inverse have uniformly bounded slopes for this small perturbation of stationary laboratory markers (also at y below the support, where it is exactly a constant small dilation). The midpoint snapshot hides a g difference of order h^β; choose h^(β+1)/sqrt(log(1/h))≈ε. This matches the upper exponent and the sign of the logarithmic correction.

For contrast, the direct velocity weights small p by **p sqrt(log(1/p))**, whereas a marker position cumulatively stores a primitive with the reciprocal square-log weight. The rates must not be interchanged. They rely on known interdiffusivity/composition, accessibility, and the specified normalized measurement noise. Run `python3 check.py | cmp - replay.txt` for exact velocity-to-position factor/sign algebra; Mills bounds and rate inequalities are analytical.
