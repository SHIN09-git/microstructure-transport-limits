# A true slip and a depleted film: what inertia can distinguish in planar rheometry

Analytic research note, author self-check, no independent replication claimed. The Newtonian, incompressible planar model is one-dimensional and linear. The results do not assume torsion, a non-Newtonian sample, or a frequency-dependent unknown instrument response. [Yoshimura and Prud'homme (1988)](https://doi.org/10.1122/1.549963) derive multiple-gap corrections in the presence of slipping layers; [their oscillatory paper](https://doi.org/10.1122/1.549982) and [McHale and Newton (2004)](https://doi.org/10.1063/1.1630373) discuss dynamic slip and interfacial layer interpretations. McHale and Newton explicitly separate the mathematical boundary condition from its physical origin (Introduction and Sect. II); fitting an impedance is not by itself evidence of molecular slip. The comparison here is between exactly matched DC models, with the full one-wall passive half-space ambiguity and a closed two-gap diagnostic specified within this model. No priority or instrument precision is claimed.

## Models and static equality

Let H>2d>0 be gap, μ>0 known bulk viscosity, ρ>0 known common density, and B>0 slip mobility per wall (slip velocity divided by traction). Model S has homogeneous liquid and equal slip B at the two walls; model L has no slip and viscosity μ_l=d/(B+d/μ) in two identical thickness-d layers, bulk μ in the middle. Let s denote the Laplace frequency (s=iω for oscillation); the fluid satisfies (μ(y)u')'=sρu. At s=0, both have resistance R=H/μ+2B. Thus every DC gap at fixed B, d, μ has the exact same wall resistance; this is not evidence of true molecular slip.

Pass to resistance r, so dr=dy/μ(y); in S each slip is a massless r-segment of length B at an end. Both intervals are [0,R] with physical wall velocities specified at its endpoints. In this coordinate u''=s m(r)u, with m=ρμ(y(r)) in a fluid and 0 in a slip segment; derivative at an end is the physical stress with outward sign. Both masses total ρH and coincide except in the two end blocks of extent B+d/μ. In each of these blocks the mass per model is ρd. Thus ||m_L−m_S||_1≤4ρd.

## Known constant slip: one low enough tone resolves the difference only at scale ωd

With real boundary vector b, let Q_s(b)=b^T Λ_s b be the quadratic Dirichlet-to-Neumann scalar (bilinear, with no conjugation). The oscillatory complex solution obeys (|u|²)''=2|u'|²+2 Re(s)m|u|²≥0 if Re(s)≥0; uniqueness follows from the zero-boundary energy identity. Therefore ||u||∞≤||b||∞. For the linear interpolant u0 with these endpoints, the Dirichlet Green kernel max R/4 gives ||u_s−u0||∞≤|s|ρHR||b||∞/4. Exact subtraction of the two equations, or integration by parts, gives Q^L_s(b)−Q^S_s(b)=s∫(m_L−m_S)u^L_s u^S_s. In particular for ||b||∞≤1:
- |Q^L_s−Q^S_s|≤4ρd|s|.
- |Q^L_s−Q^S_s−s∫(m_L−m_S)u0²|≤2ρ²dHR|s|².

Let b=(-1,+1) and write A=∫(m_L−m_S)u0². In the left layer, expressed in physical inlet distance y, u0^S=(2y−H)/(μR), and u0^L=u0^S−(2B/R)(1−y/d); the same squared difference occurs on the right. Direct integration gives
```
A = (8ρB/(μR²))(Hd/2 − d²/3) + 8ρB²d/(3R²) > 0.
```
Consequently |Q^L_{iω}−Q^S_{iω}|≥Aω/2 for 0<ω≤A/(4ρ²dHR). For the one moving wall b=(0,1) the first derivative difference is A/4: the measures are reflection symmetric, with equal total, and u0=(v0+1)/2 for the antisymmetric affine v0. The analogous lower bound Aω/8 holds for 0<ω≤A/(16ρ²dHR). The upper bound applies to every frequency in a bounded Re(s)≥0 band, even the full two-wall matrix via the polarized integral identity. Hence finite-band detection has unavoidable thickness scale: deterministic error balls of width comparable to d times the maximum frequency overlap for these two models. This concerns model-to-model separation, not a lower bound across all shear constitutive laws.

## One half-space remains exactly ambiguous with passive dynamic slip

In the semi-infinite planar geometry, a fluid of viscosity μ behind a finite no-slip layer of viscosity μ_l<μ gives precisely the same wall impedance as bulk μ alone with a frequency-dependent **passive** slip mobility. To see this, let Z_l=√(ρμ_l s), Z_b=r_* Z_l with r_*=√(μ/μ_l)>1, and z=d√(ρs/μ_l), principal square roots. Transfer across the layer gives Z=Z_l(r_*+t)/(1+r_*t), t=tanh z. Put
```
B_eff(s) = 1/Z − 1/Z_b = ((r_*²−1)/r_*) [t/(r_*+t)] / Z_l.
```
Then the homogeneous-plus-slip response 1/(1/Z_b+B_eff) is identically Z for Re(s)>0 (and by boundary limits on nonzero physical frequencies). Moreover B_eff is Stieltjes, not merely an algebraic quotient. On the upper half of the slit plane write 0<θ=arg√s<π/2, z=x+iy with x,y>0. Since Re tanh z>0 and |tan(arg tanh z)|=|sin(2y)|/sinh(2x)≤y/x, one has |arg t|≤θ. The map t↦t/(r_*+t) keeps the sign of arg t and contracts its magnitude. It follows that arg B_eff∈[-2θ,0]; the function is positive on real s>0, upper-half-plane nonpositive imaginary part, and analytic on the slit plane (Re tanh z>0 there). This is the standard Stieltjes characterization ([Schilling, Song and Vondraček, Ch. 7](https://doi.org/10.1515/9783110269338)), or equivalently the positive mixture of (s+ξ)^−1 relaxation compliances, with no instantaneous term as s→+∞ and no 1/s term as s↓0. Its zero-frequency mobility is d(1/μ_l−1/μ). Re B_eff(s)≥0 for Re(s)>0; passivity therefore cannot decide the single half-space model. If B is required to be constant instead, this equivalence is lost: impedance for constant B tends to 1/B on the positive-real Laplace axis, whereas a finite positive-viscosity layer gives asymptotic √(ρμ_l s). These are statements about the idealized model, not an instruction to take arbitrarily high instrument frequencies.

## Two finite gaps break the same analytic dynamic slip law

At each gap compare model L to homogeneous fluid with slip mobility B(s) shared by the two walls and by **both** gaps; B(s) analytic at 0 with B(0)=B. The one moving wall is sufficient. At fixed B, the model-S coefficient at order s is the above mass integral; along B(s), its chain-rule correction is -2B'(0)/R² because Q_0(0,1)=1/R. This use of analytic constant-geometry transfer is valid for complex s near zero as all resistance denominators are nonzero there. Equality in a nonzero frequency interval near 0 therefore requires
```
B'_H(0) = -R² A/8
        = -ρ B/μ (H d/2-d²/3) - ρ B² d/3 .
```
The right-hand side is affine in H with strictly nonzero slope, so no shared function B(s), passive or not, matches both gaps. More directly, normalize the observed first dynamic residual against fixed-B homogeneous prediction by -R²/2; subtract these inferred mobility slopes at H1 and H2. For pure shared slip the difference is zero; for the layer it is -ρBd(H2−H1)/(2μ). This is a low-frequency model diagnostic and in the exact model determines d if density, bulk viscosity and the inferred DC mobility are known. Wall inequivalence, unequal layer density, confinement-dependent changes and calibration errors are not covered. No hardware or laboratory measurements are supplied.

## Reproduce

`python3 check.py | cmp - replay.txt` tests exact coefficients, a finite two-gap transfer-matrix example and the half-space equality / sign on an independently sampled complex grid. Script comparisons are diagnostics, not substitutes for the analytic proof.
