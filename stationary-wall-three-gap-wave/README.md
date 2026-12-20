# Bulk shear-wave inference from three stationary-wall gap sweeps

Model-level note, author self-check. [Schrag/Guess/Thurston's wave picture as applied to the fixed transducer by Franck](https://nordicrheologysociety.org/Content/Transactions/2003/Aly%20Franck%20Measuring%20structure%20of%20low%20viscosity%20fluids%20in%20oscilla.pdf#page=5) describes sample inertia in real rheometers and plots three gaps for nominal 10 cP silicone oil (Fig. 7). The transfer machinery is classical; [multiline propagation extraction in electrical two-ports](https://doi.org/10.1109/22.85388) is a close algebraic analogue. This note makes the **stationary-wall scalar** sufficient with three gaps even with unknown fixed coatings on both ends, and gives a nonuniform-gap formula. The numerical oil example uses the published gap values but hypothetical material parameters and no digitized or raw torque data.

## Three scalar reads at one frequency

Use planar linear shear, with the same two arbitrary end coatings/slip conditions at every gap, and a homogeneous intervening bulk region whose thickness grows exactly as geometric gap H. The bulk obeys μ(s)u''=sρu, ρ>0 real, μ(s) nonzero; denote q(s)=sρ/μ(s), k=√q at that frequency. An equal-wall condition is not required. State (u,t) uses shear stress t with the same physical +z orientation at both sides. General consistent linear fluid/end transfers of determinant 1 suffice, including Navier jumps and arbitrary depth-dependent complex viscosity with an appropriate local linear constitutive relation. Write T_H=W_R C_ell W_L for the transfer across an entire gap, with same matrices W_L,W_R independent of H and ell=H−d_L−d_R. For u_L=1,u_R=0, the traction at the **stationary** right wall is Z^×_H=−1/(T_H)12: solve the first row and use det T_H=1. Driving and sensing the same moving plate would instead give a ratio of two entries and does not have the following three-gap formula.

Let b_H be minus the reciprocal of the stationary observed traction (transducer gain may multiply traction by any finite nonzero complex factor depending on s, identical across gaps). Then b_H is a common scalar multiple of (T_H)12. At equal-spaced gaps H0,H0+d,H0+2d,
```
K=(b0+b2)/(2 b1)=cosh(d sqrt(q)).
```
Indeed C_d has determinant 1 and trace 2 cosh(d k), and Cayley–Hamilton gives C_d²−2 cosh(dk) C_d+I=0; both unknown wall factors cancel in this scalar recurrence. Near s=0 the branch q(0)=0 is locally unique since cosh(d√q)=1+d² q/2+O(q²), so the actual inertia can be inferred from the full functions near DC, with ρ=μ(0) q'(0) if DC viscosity is independently calibrated. If viscosity is Newtonian and positive, q(iω)=i ωρ/μ, so any positive-frequency equality of cosh(d√q) from two ratios ρ/μ>0 implies equality of them: their arguments are on the same positive 45° ray and cosh z=cosh w forces z=±w+2π i j. This rules out the usual branch alias inside that exact Newtonian model. With an unknown absolute gain, only ρ/μ (or q for the chosen branch) is determined without viscosity calibration. A two-gap construction cannot infer q for general b(H)=A exp(kH)+B exp(−kH) with unknown complex A,B at a nonzero fixed frequency; this algebraic lower limit does not assert that all such arbitrary A,B represent a passive coating.

## Three non-equidistant gaps

Take x=H1−H0>0 and y=H2−H1>0. A linear functional on C_ell always obeys
```
sinh(k y) b0 − sinh(k(x+y)) b1 + sinh(k x) b2 = 0.
```
Use either the explicit exponential representation or the constant-coefficient ODE for each entry. Analytically divide by k near 0. At DC b_j is a common multiple of the affine positive resistance R_j, with R0>0. If b_j are analytic at zero and the common gain there is finite nonzero, then
```
q'(0) = -6 [y b0' − (x+y) b1' + x b2']
             / [y³ b0 − (x+y)³ b1 + x³ b2]       (all evaluated at 0).
```
The denominator before common scaling is -xy(x+y)[3 R1+(y−x)/μ(0)]≠0, since R1>x/μ(0). The derivative of the common gain cancels in the numerator because the DC affine combination vanishes. Thus distinct nonuniform gaps give locally an exact analytic inference, without claiming an arbitrary-frequency global branch for that case.

## Conditioning and physical scope

For equal spacing let g=min_j |Z_j^{×,observed}| before measurement error, ε<g absolute complex error. Then |δb_j|≤ε/[g(g−ε)]=E. Provided E<|b1|, the extracted K satisfies
```
|K_true−K_meas| ≤ E (1+|K_true|)/(|b1|−E).
```
From the scalar quotient: numerator change ≤2E and denominator change ≤2E. Near q=0 the inverse amplification from K to q approaches 2/d²; attenuation making traction small amplifies noise through the reciprocal. A gain common across gaps cancels, an additive parasitic torque need not, and a varying motor or fluid meniscus is not a common multiplying gain. In an ideal axial disk cross-section of radius a with shear-traction-free lateral surface, the linearized axisymmetric swirl u_theta(r,z)=r U(z) has zero radial part of vector Laplacian and zero r-theta shear stress. Under that boundary model the same transfer gives torque per angular velocity multiplied by πa^4/2, again common to all gaps. The assertion does not cover secondary flow, changing wet area, surface viscoelasticity, or end corrections in a real instrument.

## Replay

`python3 check.py | cmp - replay.txt` checks unequal wall coatings and complex slip, three equally spaced gaps at three frequencies, plus the nonuniform 0.245/0.760/1.560 mm gap geometry reported by Franck. In the latter example μ=0.010 Pa s is nominal and ρ=930 kg/m³ is an explicit hypothetical input, not inferred from Fig. 7.
