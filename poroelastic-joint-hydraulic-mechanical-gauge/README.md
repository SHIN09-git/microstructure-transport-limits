# A joint pressure–flow–normal-displacement gauge for Biot's coefficient

Author self-check. Quasistatic, homogeneous, isotropic, elastic-frame Biot half-space, zero initial condition, no mechanical body force, and **no tangential traction or displacement measurement**. This includes calibrated hydraulic boundary actuation and hydraulic output, not merely homogeneously drained or sealed mechanics. It does not cover full vector mechanical data, subsurface strain, inertia, heterogeneity or finite thickness. Joint inversion of coupled observations is a recognized problem (e.g. [Hesse and Stadler](https://doi.org/10.1002/2013JB010272)); here we give an exact parameter gauge for a particular restricted boundary operator. The prior [normal-only result](../poroelastic-mixed-drainage-exact-alias/README.md) is a separate and larger ambiguity; [finite Robin drainage](../poroelastic-robin-normal-only-recovery/README.md) removes it when α is known.

## Coupled boundary map with four invariants

Let Λ=√(−Δ_horizontal), C=sS/κ, h=M div u−αp, M=K+4G/3, S=c+α²/M, and J=αG/M. Zero shear and vertical equilibrium give h harmonic and h(0)=−2G Λw as in the earlier note. Write W for the harmonic extension of Λw into the depth. Pressure solves

    (Δ−C)p=−(2sJ/κ) W.

With chosen hydraulic boundary data, this involves only S,κ,J. This holds for calibrated inhomogeneous hydraulic Dirichlet, flux Neumann, and Robin j_out=H(p−p_res), and their spatial mixtures whenever solutions are defined. Flux j_out=κ p′(0) uses κ from the same invariants. Let p_h=(2J/S) W, so p−p_h solves the homogeneous modified Helmholtz equation, and denote its boundary trace by b. The normal stress calculation (or the two Fourier exponent coefficients of d) then is

    σ_zz=−Z_u Λw−2J Λ/(Λ+√(Λ²+C)) b,
    Z_u=2G[1−(G/M)(c/S)].

Thus the joint pressure/flux/normal operator depends on just Z_u, J, S and κ. In particular Z_d=Z_u−2J²/S is already fixed. The calculation does not Fourier-diagonalize nonconstant hydraulic boundary masks; only the constant-coefficient interior multipliers are Fourier operators. If mechanical boundary data mix normal pressure and displacement, equality of this linear boundary relation gives identical observable solutions under the same well-posed mixed boundary model. Even **the entire interior pressure field** for specified normal/hydraulic boundary data is matched; solid strain and lateral displacement need not agree.

## Rational positive pair and all compatible parameters

Given the four invariants with J>0, vary α over any values that keep the following coefficients positive:

    θ=J/α,   Z_d=Z_u−2J²/S,   G=Z_d/[2(1−θ)], M=G/θ,
    K=M−4G/3, c=S−α²/M.

The same joint boundary response follows identically. Two explicit cases, both with S=κ=1, J=1/2, Z_u=5/2:

| material | α | G | K | c | M |
| --- | ---: | ---: | ---: | ---: | ---: |
| B | 1 | 2 | 4/3 | 3/4 | 4 |
| C | 3/4 | 3 | 1/2 | 7/8 | 9/2 |

All moduli and storage are strictly positive. At s=3 and horizontal k=1 with a prescribed w=0 and pressure mode of unit surface amplitude, m=2 and σ_zz=−1/3 for both, and outward flux is −2 for both. Under a separate drained normal input, lateral/normal displacement ratios differ, 11/24 vs 23/36. Even though α=1 is allowed, a continuous interior range of α also gives distinct examples. No claim is made that the pair shares microscopic grain constants, grain moduli or porosity.

## What calibrated pressure can identify, and what remains unseen

At w=0, uniform Dirichlet hydraulic excitation p|=p_0 at one spatial mode gives b=p_0 and σ_zz/p_0=−2Jk/(m+k). If earlier normal data supply Z_d,Z_u,τ=S/κ, this active pressure test identifies J (provided the ideal normal-clamp, pressure, and force calibrations hold). Then S=2J²/(Z_u−Z_d) and κ=S/τ. So active pressure can replace the membrane in identifying these grouped parameters, but it cannot identify α separately in this model, even when the full hydraulic boundary fields are observed. A calibrated tangential displacement or pure shear readout determines G and removes the gauge. In a microphysical subclass where independently known grain modulus K_s imposes α=1−K/K_s (see [Berryman’s isotropic data discussion](https://sep.stanford.edu/data/media/public/sep/berryman/JimsSEPrpts/SEP139b.pdf)), the gauge also has at most one admissible intersection: along the gauge, K(θ)=Z_d(1−4θ/3)/[2θ(1−θ)] decreases strictly in θ because the derivative sign is −1+2θ−(4/3)θ²<0. Thus K increases with α, whereas K_s(1−α) decreases. This is an explicit independent prior, not something inferred in the example.

Run `python3 check.py | cmp - replay.txt` to verify the exact constitutive and single-mode examples. The general operator identity is the proof beyond these examples.
