# When a complete thickness-series impedance still misses chemical capacitance

Analytic inverse note, author self-check. This uses the electroneutral linear two-rail transmission-line model with homogeneous positive partial conductivities, a volume chemical capacitance and carrier-specific **resistive** contacts. The forward model is standard; see [Jamnik, Maier and Pejovnik](https://doi.org/10.1016/S0013-4686(99)00128-0) and [Bumberger, Nenning and Fleig](https://doi.org/10.1039/D4CP00975D), who emphasize interface-dependent impedance. [Pham and Jacobson's experiments](https://www.cambridge.org/core/journals/mrs-online-proceedings-library-archive/article/abs/measurement-of-partial-conductivities-in-mixed-conductors-using-blocking-electrodes/6DAB813721B7A6C84E9276CF6A2899BE) give independent motivation for avoiding unsupported contact assumptions. The result is an explicit inverse classification and ambiguity within a simplified model, not an assertion that blocking tests in general fail, a full Nernst–Planck–Poisson inverse result, or a device experiment. Spectra here are total two-terminal **admittance**, equivalently impedance wherever finite/nonzero; the electrodes apply common rail voltages, rather than separately controlling each carrier.

## Model and four DC thicknesses

On a thickness H take partial conductivities σ_i,σ_e>0, chemical capacitance per volume C>0 and unit area. Define the contact resistance length for each rail j and side k by ℓ_j^k=σ_j R_j^k≥0; r=0 is an ideal reversible contact for that rail. All material and contact parameters in each comparison are independent of H. Drives are 1 and 0 at the two external endpoints. In the bulk,
```
-σ_i u_i''+s C(u_i−u_e)=0;
-σ_e u_e''−s C(u_i−u_e)=0.
```
At the left, u_j−ℓ_j^L u_j'=1 and at the right u_j+ℓ_j^R u_j'=0. Y(s)=-Σ_j σ_j u_j'(x) is independent of x by current conservation. These equations omit independent bulk displacement current, contact capacitance, space charge, side reactions and nonlinearity. The variational conductance is positive at DC and response analytic near the nonzero oscillatory axis, by the positive dissipation form and finite-interval transfer.

Put I=ℓ_i^L+ℓ_i^R and E=ℓ_e^L+ℓ_e^R. Then Y_H(0)=σ_i/(H+I)+σ_e/(H+E). Values at four distinct positive H determine this rational function: the difference of two such candidates has numerator of degree at most three. If I≠E, the two partial conductivities and total lengths are identified as unlabeled pole-residue pairs. Positive residues rule out cancellation, but the identities “ion” and “electron” need additional information. If I=E there is only one pole and DC thickness data give their sum, not division.

## Generic exact identification from three first slopes

Assume unequal totals and fix one of the two rail labelings. Let Δ=I−E, a=ℓ_e^L−ℓ_i^L, b=Iℓ_e^L−Eℓ_i^L, q=a+Δ/2. The affine DC difference w_0=u_i−u_e satisfies
```
(H+I)(H+E) w_0(x)=Δ x+aH+b.
```
By differentiation of the Dirichlet/Robin energy form (stationarity in the interior solution), Y_H'(0)=C∫ w_0² dx. This also holds for a zero contact resistance by fixing the corresponding value or taking the limit. Thus
```
[(H+I)(H+E)]² Y_H'(0)/H = A H² + B H + D,
A=C(q²+Δ²/12), B=2Cqb, D=Cb².
```
At three thicknesses determine A,B,D. If b≠0, one obtains
```
C = 12 [A − B²/(4D)] / Δ².
```
Then recover b=±sqrt(D/C), q=B/(2Cb), a=q−Δ/2, and ℓ_i^L=(b−Ia)/Δ, ℓ_e^L=a+ℓ_i^L. The sign swap just reflects which side has which resistance. Hence exact three first derivatives resolve the generic chemical capacitance and contact splits, jointly with the DC thickness series, up to reflection and rail naming. Sensitivity deteriorates as unequal contact totals Δ or the coefficient D approach zero; this is not a rate for finite-frequency extracts under noise.

If b=0 and Δ≠0, the contact splits are proportional: ℓ_j^L=θ ℓ_j for θ∈[0,1]. Only A=CΔ²[(θ−1/2)²+1/12] remains. In particular 3A/Δ²≤C≤12A/Δ² without additional data. The interval factor 4 is not merely a low-frequency analysis artifact.

## Exact ambiguity at **every H and every frequency** in this model

Compare one-sided resistive contacts (all ℓ_j at the left, ideal right) and chemical capacitance C0 against symmetric half-resistances (ℓ_j/2 at each side) and chemical capacitance 4C0, with the same σ_i,σ_e and H. The total admittances **and the individual left currents** are exactly equal at every common frequency (in particular the physical axis), simultaneously for all H.

For the symmetric cell uniqueness implies u_j(H−x)=1−u_j(x). Both rails are exactly at 1/2 at x=H/2. Restrict to the left half, put y=2x, and scale the potential by v_j(y)=2u_j(y/2)−1. Then v_j(H)=0, and v_j−ℓ_j v_j'=1 at y=0. Direct differentiation transforms 4C0 in the half cell to C0 on the length H. The physical rail currents at the left equal those of the one-sided transformed cell because v'_j(y)=u'_j(y/2). This is a continuum equality, not an inverse fitting failure or small-noise phenomenon. It does rely on an ideal contact on both rails at one end in the representative one-sided model. Taking those length-zero contacts to small positive values and reducing the left lengths correspondingly gives arbitrarily close admittances on any fixed compact H and frequency range; the transfer and Robin solution depend continuously on those lengths and have a positive-dissipation uniqueness bound on such compacts. No universal impossibility is claimed if contact geometry is known experimentally.

An independent measurement of the *signed net chemical storage response* Q(s)=C∫(u_i−u_e) dx separates this pair if I≠E. It is identically zero in the symmetric cell. In the one-sided-left cell its DC value is -C0 Δ H²/[2(H+I)(H+E)] (choice of ionic minus electronic convention). The equivalent carrier-current readout is the **difference of the same partial current across the two ends** divided by -s (since ∂x j_i=-s C w). Measuring both partial currents only at the left does not separate the pair. Relating Q to an optical/stoichiometric observation requires an independently valid constitutive calibration, not supplied here.

There is also a separate exactly silent chemical mode when the contact lengths are carrier-independent at each end: ℓ_i^L=ℓ_e^L and ℓ_i^R=ℓ_e^R. Both rail potentials then coincide for the common drive, and the complete response is exactly (σ_i+σ_e)/(H+ℓ_L+ℓ_R), independent of C. This case is excluded by the unequal total hypothesis above; it illustrates why more frequencies cannot substitute for an excitation that couples to the hidden mode.

## Replay

Run `python3 check.py | cmp - replay.txt`. The checker solves the analytic hyperbolic/affine modal boundary equations with Python complex arithmetic for multiple thicknesses and frequencies. It also recovers generic parameters exactly by rational arithmetic and verifies the storage discriminator. No electrode or material sample was tested.
