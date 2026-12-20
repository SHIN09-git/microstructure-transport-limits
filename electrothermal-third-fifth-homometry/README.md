# A thermal third-harmonic geometry blind spot resolved exactly by the fifth

Author self-check; ideal periodically coupled resistor model, not an experimental or priority claim. The standard 3ω mechanism is classical [Cahill (1990)](https://doi.org/10.1063/1.1141498); self-heating can also produce fifth harmonics, see e.g. this [thin-film primary study](https://fys.kuleuven.be/itf/groups/joi/papers/generation-of-3rd-and-5th-harmonics-in-a-thin-sup.pdf#page=3). Unlike conventional heater-on-substrate thermometry, here the spatial pattern of Joule source and temperature readout is itself the unknown, in an illustrative finite thermal ring. The exact model separates information content, not metrology performance.

## Electrical/thermal model and what the third harmonic sees

Pass a common prescribed small current through N ideal series resistive elements. Their thermal coupling is a periodic nearest-neighbor ring with A=h I+κ Δ_N, where Δ_N=2I−shift−shift^T, h>0 is uniform local heat sinking, κ>0 uniform link conductance, and C>0 heat capacity per site. Reference resistances form a positive vector r. Local thermal law is exactly r_j(1+α θ_j) through the retained orders, with common declared α≠0 and no baseline temperature-dependent sinks or heat capacity. Electrical dynamics and spatial current redistribution are excluded; isothermal resistance order does not affect the sum. No claim is made for arbitrary wiring arrangements.

Under complex drive ε exp(s t) the coefficients of thermal response at orders ε² and ε⁴ are

    u2=(A+2Cs I)^(-1) r = G2 r,
    u4=α (A+4Cs I)^(-1) diag(r) u2 = α G4 diag(r)G2 r.

Thus normalized voltage coefficients V1,V3,V5 are respectively sum r, α r^T G2 r, and α² r^T G4 diag(r)G2 r. For a real sinusoid these are the corresponding highest-order harmonics up to the common amplitude convention. The fields are multiplied bilinearly, not Hermitian-conjugated; for real r, the Fourier formula for V3 nevertheless uses squared moduli:

    V3(s)/α = sum_k |rhat_k|²/(h+κ[2−2cos(2πk/N)]+2Cs).

The transform is unitary. Known N,h,κ,C and exact full V3 identify all symmetric Fourier power shells (distinct poles for k=0,…,floor(N/2), and real r gives pair weights), hence the entire circular autocorrelation. But those observations cannot distinguish two different patterns with identical autocorrelation. This is broader than matching only the third harmonic at one or several frequencies, and does not depend on numerical inversion; inverting noisy poles is a separate problem.

## A constructive all-frequency fifth-harmonic split

For N=12 take binary high-resistance locations S={0,1,4,6} and T={0,1,3,7}, with r_j=b+d χ_j, b>0,b+d>0,d≠0. Both have four high sites and the same circular pair counts [4,1,1,1,1,1,2,1,1,1,1,1]; their cyclic gap multisets are different, so they are not translates/reflections. Thus their V1 and V3 are exactly the same for any common thermal constants in this model. Their V5, however, differs at every s=iω with real ω (and for positive real s). Defining x=2+(h+2Cs)/κ and y=2+(h+4Cs)/κ, the difference is

    V5_S−V5_T = −(α² d³/κ²) (x+y) / [x y (x²−3)(y²−3)].

For the proof, all terms with fewer than three χ factors in the cubic V5 cancel by equal mean and pair counts. Let f_d,g_d be even ring convolution kernel values of the normalized resolvents of x I−shift−shift^T and y I−shift−shift^T at cyclic distance d. Direct enumeration of `sum_{i,j,k in S} f(dist(i,j))g(dist(i,k))` minus the analogous triple sum for T yields

    (f1−f5)(g4−g2)+(g1−g5)(f4−f2).

Normalized resolvent identity: with w0=1,w1=x/2,w_(j+1)=x w_j−w_(j−1), values are f_d=w_(6−d)/(xw6−2w5), by the difference equation and cyclic reflection. The two needed differences simplify to f1−f5=1/(x²−3) and f4−f2=−1/[x(x²−3)], and similarly for g using y. Multiply by κ^(-2) for the physical resolvents. For Re s≥0, Re x,Re y>2, so neither the numerator nor denominators vanish. At h=κ=C=α=d=1 the steady-limit difference is −1/54; at positive real s=1 it is −3/8855. The stored checks use exact rational ring matrices and all geometric pair/triple counts.

This demonstrates shape information outside the third-harmonic autocorrelation in one clean materials model, not universal recoverability from fifth harmonics. The leading fifth-harmonic voltage scales as the fifth power of drive amplitude; fixed nonlinear calibration law, asymmetric contacts, temperature-dependent thermal properties, or unrelated higher electrical nonlinearities can change interpretation. The proved effect does not imply useful signal-to-noise in an actual measurement.

Run `python3 check.py | cmp - replay.txt`. Includes rational checks of the analytic resolvent contrasts and weights.
