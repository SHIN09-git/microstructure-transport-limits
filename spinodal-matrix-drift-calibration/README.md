# Recovering multicomponent phase-field dynamics despite common time-varying optical mixing

Author-checked research draft; no independent review or microscope experiment.

The [passive matrix covariance result](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8bed78599ec3b6f5d5599d7ccfbfa59dcaf08b63/spinodal-passive-matrix-ordering) gives exact trace integrals through time-ordered propagation, but ordinary matrix logs of finite quench windows can fit the wrong constitutive matrices. Here common time-dependent optical mixing has a different structure from diffusion. We derive an exact calibration by any observable conserved reference mode, and a sharp deterministic short-window inverse even without that reference. Local wavelength response matrices are still the assumed model, not a claim about arbitrary motion blur, projection, or specimen heterogeneity.

## A common optical drift model

For each enrolled spatial mode with p=|q|², the vector of independent composition fluctuations has linear generator L_p(t)=−pB(t)−p²A(t), and centered process innovations independent of earlier measurements. The covariance experiment can retrieve the observed transition F_p(t,s) via an earlier cross-matrix anchor, assuming invertible past signal covariance. Allow an unknown sensor of the form
```
G_q(t)=g_q D(t) G .
```
Here g_q≠0 is a fixed scalar transfer (phase and blur allowed), D(t) is a common invertible mixing drift, and G is an unknown fixed full species mixing. This model allows noncommuting D and L, but not frequency-specific time drift or frequency-specific non-scalar species mixing. F_p then equals D(t)G Φ_p(t,s) G⁻¹D(s)⁻¹ exactly; g_q cancels. No Gaussian assumption is needed for these complex field covariances. Intensity-only observables do not in general retain a matrix transition.

## Exact finite-window calibration with a conserved reference

If the spatial mean mode p=0 is observable with full-rank **replicate-to-replicate** concentration covariance, its true transition is I by mass conservation. Then
```
P(t)=F_0(t,t₀)=D(t)D(t₀)⁻¹,
P(t)⁻¹ F_p(t,s) P(s) = G_* Φ_p(t,s) G_*⁻¹,  G_*=D(t₀)G .
```
The cancellation is exact and uses no matrix logarithm, commutation, or small window. If every replicate has the same mean, p=0 has zero covariance and this argument cannot be used; an independently calibrated invariant reference through the same optical map could replace it. One must also check that reference perturbations do not change the constitutive regime of the nonzero modes. This step removes optical drift only; the corrected finite propagators still have physical time ordering as in the linked result.

## Without a reference: three modes and the optical intercept

The infinitesimal observed generator is
```
J_p(t)=∂_t F_p(t,s)|_(t=s)
      = K_opt(t) − p D(t)G B(t)G⁻¹D(t)⁻¹
                 − p² D(t)G A(t)G⁻¹D(t)⁻¹,
K_opt=D' D⁻¹.
```
Thus three distinct mode squares determine the common left intercept K_opt and the two imaged constitutive matrices by an ordinary scalar Vandermonde solve applied entrywise. Integrate P'=K_opt P, P(t₀)=I, and conjugate the two imaged coefficients using P. The result is the physical A(t),B(t) in a single fixed species similarity G_*, not in a drifting optical basis. If G_* is unknown, absolute constituent units and fixed labels still need calibration. Given these labels and suitable response irreducibility/Hessian assumptions on a composition family, the [multicomponent constitutive inverse](https://github.com/SHIN09-git/microstructure-transport-limits/tree/d541b8041cc07bf3bc09049df094297fec4bed4e/spinodal-multicomponent-linear-inverse) is a distinct downstream step.

A finite-window estimator does **not** substitute a large-window matrix log for J. On a fixed interior time interval, assume J of each enrolled mode has a uniform C² time bound, D and inverse controlled, and population observed cross-covariances (including anchor) reported with error at most δ and uniform inverse conditioning. Evaluate
```
(1/h) log F_p(t+h/2,t−h/2)
```
with the principal log near I. Symmetric time averaging gives J_p(t)+O(h²); the leading ordered commutator over the window is O(h³) thanks to time Lipschitz J, and the usual cubic Dyson-log remainder is O(h³). The covariance and matrix-log perturbation contributes O(δ/h). Therefore h≈δ^(1/3) gives a uniform O(δ^(2/3)) error in the three instantaneous matrices and in K_opt. Integrating the calibrated ODE over the fixed interval preserves that order by Gronwall, as does fixed-coordinate similarity when norms and inverses stay bounded. This is a population error statement, not a statement about observation rates at arbitrary real specimens.

**Sharpness under the stated smoothness/data norm.** In a scalar member with one controlled physical baseline coefficient and fixed optical map, perturb A by d h² ψ((t−t*)/h) for a fixed compact smooth bump, retain positivity and leave B unchanged. It changes the instantaneous coefficient by order h² while the time-integrated drift, uniformly across any fixed bounded set of enrolled mode squares and windows, changes at most O(h³). Starting from equal bounded covariance and using no process innovation gives all reported two-time matrices within O(h³); add fresh bounded optical noise if desired without changing cross matrices. This gives a matching deterministic ambiguity at δ≈h³ under the uniform C² prior and fixed bounded wavelength set. An analogous optical-drift lower example perturbs D'D⁻¹ by a scalar time bump of the same order; observable gain then changes only by O(h³). This does not cover unbounded wave numbers, direct K sensors, arbitrary smoothness priors or inverse eigenstrain processes.

Run `python3 check.py | cmp - replay.txt` for exact affine-matrix Vandermonde cancellation, conserved-reference transfer and optimal short-window balance. Covariance calibration, optical commutation assumptions, and full signed mode preparation/readouts are explicit. No instrument resolution, experiment, or journal tier is claimed.
