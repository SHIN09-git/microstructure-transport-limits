# One segmentation, three spatial patterns: remove a scalar contact drop without noise blow-up

Author-side checked stage theorem; no measurement, implementation, independent review or priority claim. Contact-impedance estimation is established in practical electrode models, for example [Demidenko et al.](https://doi.org/10.1109/TBME.2011.2125790). The result here is a different, explicitly idealized layered measurement setting: known prescribed cellwise current-density patterns; an unknown uniform scalar series contact drop added to the read voltage; the same segmentation, material and contact nuisance for three patterns. It combines high-mode collar shielding with the [exact Fourier alias weights](../layer-depth-segmented-current-fourier-alias/README.md). It does not solve a complete electrode boundary problem.

## Model and three measurements

In the normalized flat slab, let Z(q)>0 be the top voltage gain at positive lateral wavenumber q when the bottom is grounded. The actually read spatial voltage is the slab's top voltage plus c times the prescribed top current density, where c is an unknown constant common to all cells and all three patterns. Thus its mode gain is Z(q)+c. Suppose the top collar to at least depth ρ>0 has constant coefficient a in a known compact positive interval (a itself need not be known). The high spatial modes satisfy
Z(q)=1/(q√a)+e(q),   |e(q)|≤C q⁻¹ exp(−2q√aρ)
for large q, by the collar reflection identity in the predecessor. The deeper profile need only be uniformly positive and bounded. Let the desired gain be the contact-free Z(κ), for fixed κ>0.

Take N≥16 cells, a multiple of 8, with the same midpoint cell-average voltage convention as before. At each of the three integer modal indices m₀=1,N/8,N/4, use the cell-midpoint values of cos(m₀θ) as the prescribed density. Divide the normalized aggregate by twice the squared magnitude of its fundamental Fourier coefficient as in the predecessor. The result T_(N,m₀) is exactly
sum over m=|m₀+ℓN|>0, ℓ∈ℤ, of (m₀/m)² [Z(κm)+c].
For each of these choices the positive m are distinct, with the three patterns distinct. The aggregate is O(ε)-accurate when all cell-average voltage errors are bounded by ε: the fundamental coefficient is uniformly separated from zero because m₀/N≤1/4.

## Algebra that preserves absolute noise stability

For s=1/8,1/4, write A_s=s²∑_{ℓ∈ℤ}|s+ℓ|⁻², B_s=s²∑_{ℓ∈ℤ}|s+ℓ|⁻³, and J_s=B_s/A_s. The two high-pattern normalized voltages V_s=T_(N,sN)/A_s obey
V_s = c + h J_s + O(ε + N⁻¹ exp(−C₀ N)),     h=(κN√a)⁻¹,
where one may take C₀=2κ√a_minρ/8. This follows by applying the high-mode collar bound to every alias, all of which have m≥sN, and summing the inverse-cube series. The normalized coefficients are uniformly well separated: exact rational finite sums with interval tails give 7.63<J_(1/8)<7.65 and 3.41<J_(1/4)<3.42. Thus solve the two-by-two system for estimates ĉ,ĥ, with error O(ε+N⁻¹exp(−C₀N)) in each estimated variable. Importantly h contains the factor N⁻¹; trying to estimate a itself in absolute error would not enjoy the same conditioning.

For the low pattern m₀=1, let D_N=∑_{m≥2,m≡±1 (mod N)}m⁻² and B_N the corresponding cube sum. The exact response gives
T_(N,1) = Z(κ) + (1+D_N)c + NB_N h + O(ε+N⁻³ exp(−C₁ N)).
Both 1+D_N and NB_N are uniformly bounded; C₁ may be chosen at least C₀ for large N. Subtract the two estimated nuisance terms to obtain contact-free gain with total error O(ε+N⁻¹exp(−C₀N)), without dividing a low-pattern grid difference by N⁻². This uses three current patterns on **one** segmentation, not three chips or changes of contact.

If the collar is merely Hölder graded, the [graded-profile bound](../layer-depth-graded-collar-alias-extrapolation/README.md) instead makes the residual O(N⁻¹⁻ᵅ), still without a noise-amplifying factor in this constant-contact model. This theorem does not cover spatially varying or current-dependent contact, equipotential electrode constraints, mutual coupling, fabrication gaps, uncalibrated signs, or changing the drive between specimens. It estimates one gain; it does not validate a physical interface model.

Run `python3 check.py | cmp - replay.txt` for exact rational bounds on J separation and a noiseless calibration identity. Tail estimates use a decreasing integral comparison for reciprocal powers.
