# A reciprocal Fourier multiport test, robust to unknown positive channel gains

Author-checked research note; not peer reviewed. An individually positive-phase **cross** readout is not evidence against Fourier conduction. Comparing cross and auto channels yields a calibration-robust necessary test for the same ordinary Fourier model class.

Consider a linear, time-independent reciprocal Fourier system with positive heat-capacity inner product and a nonnegative self-adjoint conduction operator A, with matched conjugate heat-input/temperature-output ports B. It includes passive reciprocal contact or leakage terms in the quadratic form, arbitrary layers, and the ordinary finite conductance graph. Its transfer matrix is M(s)=R+B*(A+s)^{-1}B, where R is a constant real symmetric term. If the ports are form-bounded rather than bounded in the energy Hilbert space use B=(A+1)^{1/2}B₀ in the form-dual sense with B₀ bounded; the transfer then has a spectral representation with measure (1+r)B₀* dE_A(r) B₀, and finite ∫(1+r)^{-1}dM. This is a matrix-valued Stieltjes representation up to the constant term. Layered Fourier modeling in thermoreflectance is classical, e.g. [Cahill](https://doi.org/10.1063/1.1819431); the following test requires matching physical input/readout profiles for each port, not just spatial proximity.

## Calibrated multi-frequency test

For ω_a>0 let M_a=M(iω_a). The block matrix

    K_ab = (M_a−M_b*)/[−i(ω_a+ω_b)]

is positive semidefinite, since K_ab=∫ dΣ(r)/[(r+iω_a)(r−iω_b)] is a spectral Gram matrix with positive matrix measure Σ. A common Hermitian offset cancels. A common positive gain or calibrated diagonal congruence preserves the test. Independent unknown gains changing with frequency do not in general preserve this cross-frequency test. At one frequency the test says −Im_H M is positive semidefinite, where Im_H M=(M−M*)/(2i); for real reciprocal profiles this is also the entrywise imaginary part because M is symmetric.

## Two-port determinant without individual gain calibration

Suppose the measured Y_ij at one frequency satisfies Y_ij=a_i b_j M_ij+R_ij' for positive real detector gains a_i, pump gains b_j and arbitrary real offsets R_ij'. This allows unknown unequal gains and does not require them to be constant across frequencies for this one-frequency check. Set S_ij=−Im Y_ij entrywise. Then necessarily

    S₁₁≥0, S₂₂≥0, S₁₂ S₂₁≥0, S₁₁ S₂₂−S₁₂ S₂₁≥0.

The last determinant is multiplied from the physical two-port determinant by a₁a₂b₁b₂>0, so its sign is measurable without knowing any of these gains. Reciprocity also requires the two measured cross imaginary parts to vanish together under this gain model. If each S reading is known within an error η_ij, obtain a robust certificate by taking the interval upper end of S₁₁S₂₂−S₁₂S₂₁ from all four endpoint products for each pair; negativity still rejects the model. Unknown complex electrical phase, nonconjugate optical depth profiles, or an external nonthermal filter are outside the test assumptions. Passing is not proof of Fourier conduction.

### Ordinary Fourier cross channel with positive imaginary part

For a unit three-node chain with unit leaks at the endpoints and unit heat capacities, A has diagonal 2 and neighboring off-diagonal −1. Excite and read the endpoint ports. At ω=4 the cross impedance is 1/[s₀³−2s₀], s₀=2+4i, and its imaginary part is 3/1130>0. Both auto impedances have imaginary part −223/1130, so the calibrated determinant inequality passes. This passive example uses positive separate ports, not subtraction of measured signals. See also the [offset-beam scalar obstruction](../fourier-offset-stieltjes-cutoff/README.md).

Replay: python3 check.py | cmp - replay.txt.
