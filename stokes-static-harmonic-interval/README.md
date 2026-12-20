# Static no-slip permeability from finitely many harmonic readings

Author-checked spectral bounds, not independent peer review or an instrument model. The Stokes spectral representation and its electrical mass are classical [Avellaneda–Torquato](https://doi.org/10.1063/1.858194). [Ou](https://doi.org/10.1088/0266-5611/30/9/095002) uses the same representation for positive-residue reconstruction from distinct frequencies. This note identifies a rigorous interval for an unmeasured DC value without choosing a particular reconstruction. Sharpness refers to positive spectra, not realizability by pore geometries.

## Physical support

In a periodic unit cell with no slip and unit viscosity and density, write the directional permeability transfer as K(s)=⟨f,(A+sI)^(-1)f⟩ for the positive Stokes operator and the projected constant force. Using inverse rates x=λ^(-1) gives a finite positive spectral measure μ and

    K(s)=∫ x/(1+s x) dμ(x),   k=K(0)=∫ x dμ(x).

If the solid volume fraction is ψ>0, periodic zero extension gives |mean v|²≤(1−ψ)||v||₂². Apply the ordinary torus Poincaré inequality to v−mean v: λ≥4π²ψ. Thus any upper inverse-rate cap L≥(4π²ψ)^(-1) is available, or replace it by a better independently proved cap. In three dimensions, if C₆ is a periodic Sobolev–Poincaré constant then another valid cap is (4π²)^(-1)+C₆²ψ^(-1/3), since on the solid v−mean v=−mean v. Neither requires a reach prior. Classical Hodge projection gives the spectral mass from the directional electrical conductance with unit fluid conductivity and insulating solid, for smooth pore domains; without it, mass≤1−ψ simply from the norm of the projected force. Use unit whole-cell normalization in both measurements.

## One harmonic frequency

For ω>0 let a=Re K(iω)>0 and b=−Im K(iω). The probability ν given by dν=x dμ/[a(1+ω²x²)] has mean t=b/(ωa). Then k=a(1+ω² Eν x²). Without a mass measurement, Jensen and x²≤Lx give

    a(1+ω²t²) ≤ k ≤ a(1+ω² L t).

In particular measuring the in-phase response at a sufficiently low frequency automatically brackets DC to factor 1+ω² L², independent of reach or the size of k. If a=0, k=0. This does not ensure accuracy of the apparatus at low frequencies.

If exact spectral mass M is also known, put h=M/a−ω²t=Eν(1/x). For 0<t<L and h≥1/t, the sharp upper endpoint becomes

    k ≤ a [1+ω²(t(L+y)−Ly)],   y=(L−t)/(Lh−1).

Indeed x²≤(L+2y)x−(2Ly+y²)+Ly²/x, with slack (L−x)(x−y)²/x. The mean-t law on {y,L} has precisely inverse moment h and attains the upper bound. The same lower endpoint is an infimum: take the mean-t law on {s,u} for s↓0, u=(t−s)/(1−h s)→t, which has inverse moment h and second moment tending to t². For interior t, sufficiently small s gives u≤L; equality cases h=1/t or t=L are single atoms. All positive-rate examples invert the weight via dμ=a(1+ω²x²)dν/x, have finite mass M, and match the exact harmonic reading.

## Many frequencies with known mass or deterministic errors

For distinct positive ω_j, j=1,…,d, let D(x)=∏_j(1+ω_j²x²) and D_j=D/(1+ω_j²x²). Use unknown moments z_l=∫ x^l dρ through degree 2d+1, where dρ=dμ/D. Keep the following affine constraints in the moments:

* Re K(iω_j)=∫ x D_j dρ and −Im K(iω_j)/ω_j=∫ x² D_j dρ; use interval constraints if the data are boxes.
* μ mass =∫ D dρ, known, interval-valued, or bounded by 1−ψ.
* Minimize and maximize k=∫ x D dρ.

The exact remaining feasibility conditions are the positive semidefinite matrix pair, indices i,j=0,…,d,

    [z_(i+j+1)] ⪰ 0,   [L z_(i+j)−z_(i+j+1)] ⪰ 0.

Necessity follows by integrating weighted squares. Sufficiency follows by [odd-degree Markov–Lukács](https://arxiv.org/pdf/0812.4279) and separation from the closed cone of positive moment vectors on [0,L], closed by compactness and the constant coordinate controlling total mass. This supplies an exact interval for the compact positive-spectrum relaxation and a guaranteed outer interval for any physical Stokes domain. For exact data the polynomials D_j are a basis of even polynomials up to degree 2d−2 (evaluate at x²=−1/ω_i²), so the harmonic readings determine z_1,…,z_2d. Exact mass also fixes z_0; the single remaining variable z_(2d+1) enters the objective positively. If using a numerical SDP, certify rounding rather than treating approximate eigenvalues as exact positivity.

The point x=0 is a limiting infinite rate; its mass is unobservable at finite frequencies and contributes nothing to static permeability. For exact harmonic data and exact mass, interior normalized moment vectors through degree 2d also give endpoint sharpness in closure for strictly positive x: a representing auxiliary law can reserve small positive weights at 2d+1 distinct positive nodes (subtract these sufficiently small weights using interiority). Mix in an arbitrarily small proportion of this auxiliary law, move any zero mass to small positive x, and restore all moments through degree 2d by adjusting the reserved weights with the invertible Vandermonde. Corrections tend to zero for each fixed mixing proportion. Let the mixing proportion tend to zero. Finite atomic representatives exist by the finite-dimensional conic hull representation. A boundary moment vector forces support on the finite roots of a nonzero separating nonnegative polynomial of degree≤2d, hence has unique weights; data originating from a positive-rate law cannot then require a zero atom. No assertion is made that any limiting or discrete abstract spectrum is realized by a physical pore.

## Reproduction

Run `python3 check.py | cmp - replay.txt`. A synthetic rational three-atom spectrum checks the one-frequency formulas and the two-frequency Schur-complement endpoints. The true value is 23/168 and printed interval bounds round outward. There is no PDE solve or experimental validation in the replay.
