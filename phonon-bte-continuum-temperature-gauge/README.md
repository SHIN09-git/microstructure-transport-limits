# Exact nonuniqueness of a full Boltzmann grating pseudotemperature with continuous velocities

Research draft, author self-checked; no independent review, measured sample or priority claim. The forward law is Eq. (4) of [Minnich, Phys. Rev. B 91, 085206](https://doi.org/10.1103/PhysRevB.91.085206), taking the source proportional to heat capacity and a continuum of positive rate/velocity weights. T is specifically the energy-conservation **pseudotemperature** in his Eq. (3); the result is not for separate mode/flux/energy-density observables, arbitrary source spectra, or a known dispersion and heat-capacity measure. It does not invalidate the spectrally parameterized and synthetically tested retrieval of [Forghani, Hadjiconstantinou and Péraud, Phys. Rev. B 94, 155439](https://doi.org/10.1103/PhysRevB.94.155439). It contrasts with the [finite-velocity uniqueness criterion](../phonon-bte-finite-velocity-identifiability/README.md).

**Main result.** There exist distinct probability laws of (collision rate a, projected velocity v) in a common bounded disk centered at (2,0), strictly positive and bounded in density on that disk, with identical projected-velocity marginal and strictly positive bounded rates. They give identical normalized pseudotemperature transfer H(s,q) for **all** s>0 and q real (not merely a finite band). Their weighted rate means differ; all moments and positivity are admissible without introducing an atom or a single-velocity degeneration. Overall heat capacity can independently be matched by choosing the otherwise invisible common scale of mode weights for each material.

## Observable ratio and a gauge

The probability law ν represents normalized mode weights C a. Set W=s+a+iqv and M(s,q)=∫log W dν, using the right-half-plane branch. Then

     H = [∫ W^(-1)dν]/[1−∫a W^(-1)dν]
       = M_s/(s M_s+q M_q).

The denominator is nonzero for positive s as in the finite-velocity note. The ratio is unchanged by composing M with a scalar analytic F with nonzero derivative on its range, but that algebra alone does not give an admissible new positive spectrum. We next prove a concrete realization of F(M)=M+c exp(−M).

## Mean law and bounded derivative

Take ν₀ uniform on the radius-one disk centered at (2,0). Use the unit-mass Dirichlet-mean transform of [Cifarelli and Regazzini](https://iris.unipv.it/handle/11571/114401). Specifically there is a probability law ψ of a point in the disk with

     ∫ (s+A+iqV)^(-1) dψ(A,V) = exp[−∫ log(s+a+iqv)dν₀(a,v)].

For completeness, approximate the uniform disk by finite supported probabilities of masses α_i summing to 1. For a Dirichlet vector of weights with parameters α_i, the identity E[(∑w_i t_i)^(-1)]=∏t_i^(-α_i) follows by integrating independent gamma variables with exponential weights t_i and changing variables to their total and normalized proportions; here the exponent of the total is zero because ∑α_i=1. It holds first for positive real t_i, then holomorphically when their real parts are positive. Weak limits of the weighted vector averages exist by compactness; the same identity holds for every real linear projection by the corresponding positive transform, whose moment expansion fixes the projection law. In particular the centered mean law is rotationally invariant, by equality of every rotated directional projection.

To realize the gauge as a signed density correction, it is crucial that ψ has a bounded first derivative in its A coordinate, with zero trace at the disk boundary. Here is an explicit verification. For any centered scalar projection the base ν₀ has semicircle density (2/π)√(1−t²) on [−1,1]. Let F₀ its CDF and U the real log potential. Its Cauchy transform is 2(z−√(z²−1)) with the branch asymptotic to z, by integration of the semicircle density or its Catalan moments. Thus U′(t)=2t in the interior and U(t)=t²+constant there. Stieltjes inversion of the Dirichlet-mean identity gives the centered mean projection density
     
     f(t)=π^(-1) exp[−U(t)] sin(π F₀(t)),   |t|<1.

The sign of the upper-half-plane boundary imaginary part is negative; using 1−F₀ instead of F₀ in the sine is equivalent. There is no edge atom, since the Cauchy transform has bounded limits even there; on interior compact intervals convergence of this transform to its continuous boundary values proves absolute continuity by Stieltjes inversion. The formula gives f smooth and even near zero, f′(1)=0, and f′=O((1−t)^(1/2)), f″=O((1−t)^(-1/2)) near t=1. These follow by differentiating F₀′ and using the smooth bounded factor exp(−t²−constant).

Radial Abel inversion then yields the joint centered disk density
     
     g(r) = −π^(-1) ∫_r^1 f′(t)/√(t²−r²) dt.

Indeed it is integrable and reproduces f via 2∫_|t|^1 g(r)r/√(r²−t²) dr; exchanging the order uses the elementary integral ∫_t^u r dr/[√(r²−t²)√(u²−r²)]=π/2. Rotationally invariant signed measures are determined by one projection (rotate to all projections and use moments), so this signed candidate is the actual positive mean law. In the Abel formula write t=√(r²+y²). Then g=−π^(-1)∫_0^√(1−r²) f′(t)/t dy. Its integrand near t=0 is smooth and even. The derivative in r of f′(t)/t equals r[t f″(t)−f′(t)]/t³ and is bounded near t=0 since f is smooth even there. Away from zero it is bounded by C(1−t²)^(-1/2). The latter integrates in y to a uniform constant. To justify differentiation despite the moving endpoint, truncate the t-integral at t=1−η in its y-form: on each compact r<1, the differentiated upper endpoint term tends uniformly to zero because f′(1−η)=O(√η); the derivative integral converges locally uniformly by the displayed integrable bound and its explicit boundary-tail integral. Thus g has uniformly bounded radial derivative for 0<r<1. It tends to zero at r=1 by the vanishing of f′(t) and the shrinking interval in y. Extending by zero outside the disk makes it a globally Lipschitz function of the point; translation by (2,0) does not change the statement. In particular distributional ∂_A g has an ordinary bounded density with no surface mass. This last fact is necessary for positivity of the perturbation below.

## Positive spectral pair with exact equal response

Take ν_c=ν₀−c ∂_a g(a,v) da dv with |c| strictly smaller than the uniform density 1/π divided by twice the derivative bound. The law is positive with the same support, mass, and velocity marginal, since its derivative term integrates to zero on each line in a. It is even in v. Integration by parts on the whole plane gives
   
     M_c = M₀ + c ∫ (s+A+iqV)^(-1)dψ = M₀+c exp(−M₀).

Also ∫a dν_c−∫a dν₀=c, so the change is not a representation or labeling trick. The derivatives of M_c share the factor 1−c exp(−M₀). For sufficiently small |c| this is nonzero on the whole data domain, since the Dirichlet-mean transform above is bounded by 1/(s+1)≤1 because A≥1. Cancelling the factor gives H_c=H₀ exactly. If total microscopic heat capacity C is fixed, multiply each normalized ν by its corresponding constant so that ∫ C = (scale) ∫ a^(-1)dν; the scale already cancels from H. No claim is made that such synthetic spectra are realized by a particular crystal dispersion. They show why finite-velocity full-response identifiability does not extend to all continuous weighted spectra of this model.

Run python3 check.py | cmp - replay.txt. The check verifies the radial semicircle coefficients and the formal Dirichlet-mean transform algebra through finite order; the proof above supplies the continuum and positivity arguments.