# Three collocated readings calibrate a homogeneous Cattaneo half-space

Research note, author checked, not peer reviewed. The [lateral Stieltjes threshold](../cattaneo-collocated-stieltjes-threshold/README.md) distinguishes exact model classes. This note addresses parameter calibration **assuming** the homogeneous Maxwell–Cattaneo model is correct: two zero-lateral-mode complex responses and one nonzero-mode complex response suffice to recover relaxation time τ and diffusivity D=k/C, with an unknown common real series contact and unknown common positive gain. With calibrated gain the same data recover k, C and the contact separately. This does not fit a real thermoreflectance setup, which may have mode mixing, transducer layers or an alternative constitutive law.

The measured port model is
```
Y(ω,ξ) = G [R + K (1+iτω)/sqrt((iτω)^2+iτω+Dτξ²)],
K=sqrt(τ/(kC)),   D=k/C,
```
where G>0 is a constant gain and R≥0 is a constant real series resistance, common to all three measurements. The square root is the normal-decay branch. A known complex phase calibration is essential: an unknown phase rotation would mix the contact into the imaginary part and invalidate the first step.

## 1. Two spatially uniform readings uniquely find τ and the amplitude scale

At ξ=0 the normalized impedance is sqrt(1−i/(τω)). Define
```
g(q)= − Im sqrt(1−i/q)
    = 1/[sqrt(2) q sqrt(sqrt(1+q^(-2))+1)]    (q>0).
```
For distinct frequencies 0<ω_1<ω_2 their negative imaginary values have ratio
```
H(τ)=g(τω_1)/g(τω_2).
```
The contact does not enter this ratio and the measured positive scale G K cancels. The logarithmic derivative of g is
```
d log g(q)/d log q = −1/2−1/[2 sqrt(1+q^(-2))],
```
strictly decreasing from −1/2 to −1. Hence the log derivative of H is strictly positive, being the difference of this decreasing function at q_1<q_2. The range of H is precisely (sqrt(ω_2/ω_1),ω_2/ω_1) by the small- and large-q asymptotics. The calibration is unique for exact admissible data. An extracted ratio outside this range is inconsistent with the noiseless assumed model; noisy data need a fit or a tolerance, not an automatic rejection.

After τ is known, either imaginary value recovers the measured amplitude \(\mathcal K=G K\), and either real value recovers the measured contact \(\mathcal R=G R\) after subtracting the predicted real half-space part. The redundant real equality is a model-consistency check. A second real-only contact parameter is not being hidden in this step.

## 2. One additional spatial mode recovers D

At any known ξ≠0 and positive frequency ω_3 normalize its complex reading by the just-calibrated quantities:
```
z=[Y(ω_3,ξ)−𝓡]/𝓚,     p=iτω_3.
```
Then
```
a=(1+p)^2/z²−p²−p,     D=a/(τ ξ²).
```
For exact admissible data the inferred a is a nonnegative real number; an imaginary residual gives an extra check at this one spatial sample. In addition to τ and D, with known G one recovers
```
R=𝓡/G,   K=𝓚/G,   k=sqrt(D τ)/K,   C=sqrt(τ/D)/K.
```
With unknown G there is a genuine remaining scale ambiguity: rescale k and C by a common factor, R by the reciprocal factor, and G by the same factor as k,C, which keeps all these data while changing their absolute values. No algorithm can resolve that invariance without information beyond this model.

## 3. Conditioning and relation to passive alternatives

On a positive compact prior for τ, D, and the amplitude \(\mathcal K\), at fixed distinct positive ω_1,ω_2 and nonzero ξ, the exact formulas are locally Lipschitz in the three measured complex values (or give a Lipschitz two-model feasibility comparison). Indeed H' is strictly positive with a positive minimum on that compact τ interval; g and |z| stay away from zero on the admitted compact ranges; all other operations are smooth there. This does not give uniform sensitivity over all τ or beam sizes. Both extreme regimes make the log ratio almost constant, so the two chosen frequencies should not both be far to the same side of q≈1 if calibration matters. That design conclusion follows directly from the derivative, not an estimated noise performance.

Zero-lateral impedance by itself [has an exact passive RC analog](../cattaneo-collocated-stieltjes-threshold/README.md). Consequently these fitted τ and D do not by themselves prove a hyperbolic law rather than a more flexible alternative. If the independently controlled spatial mode is above the modeled cutoff, a second complex reading at that same mode gives the [contact-invariant two-frequency discriminator](../cattaneo-two-frequency-certificate/README.md). These are two distinct tests: internal parameter identifiability and separation from an external positive-relaxation class.

## Replay

With Python 3 and SymPy, run `python3 check.py | cmp - replay.txt`. It checks the imaginary-root expression and derivative, the exact one-mode algebraic recovery of a, and the remaining gain/contact scaling symmetry. No measurement data are used.
