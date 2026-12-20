# Exact normal-response aliases under arbitrary drained/sealed surface partitions

Author self-check. Homogeneous isotropic **quasistatic linear Biot** half-space with elastic frame, constant positive storage/mobility, zero initial fields, and zero tangential surface traction. No finite-thickness, inertial, moving-friction, or experiment claim. [Lin (2020)](https://doi.org/10.1016/j.ijsolstr.2019.11.020) studies the forward force relaxation of a fixed flat punch on completely pervious, impervious, and mixed-drainage poroviscoelastic half-spaces. The author’s abstract identifies joint solid/flow interpretation as challenging; it does not state this inverse theorem. The result below is for the elastic-frame Biot submodel and is about what normal-only data can identify, not a new forward method for Lin’s full frame class.

## Claim and exact example

The entire normal boundary operator, for every positive Laplace parameter s and every fixed drained/sealed surface partition, depends only on

    S=c+α²/M,   β=c/S,   M=K+4G/3,
    Z_d=2G(1−G/M),   Z_u=2G(1−Gβ/M),   C=sS/κ.

Here G,K are shear and drained bulk moduli, c is fixed-strain storage, κ is hydraulic mobility, and α is the Biot coefficient. The dependence holds for displacement-to-normal traction, hence transfers to well-posed mixed normal contact with the same geometry and partition. A drained patch has p=0 and a sealed patch has zero normal fluid flux; no nonzero hydraulic excitation or output is included. In particular switching the hydraulic boundary, varying punch size, or measuring the entire normal spatial field need not identify G,K,c,κ even if α is known.

Two positive materials with known α=1:

| material | G | K | c | κ | S | β |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 3/2 | 5/2 | 2/9 | 4/9 | 4/9 | 1/2 |
| B | 2 | 4/3 | 3/4 | 1 | 1 | 3/4 |

Both give Z_d=2, Z_u=5/2, C=s. Uniqueness of the Laplace transform then matches the causal normal response (including fixed-area normal contact). This is an exact normal-only data restriction for the model, not material discovery by fitting a dataset.

## Derivation, including mixed drainage

Use depth z>0 and horizontal Fourier modes; orient a mode of length k>0 along x and write displacement (i v,w) times exp(ikx). Put d=div u, λ=K−2G/3 and h=M d−α p. Linear equations with no body forces or sources are

    GΔu+(λ+G)∇d−α∇p=0,
    s(c p+αd)−κΔp=0.

Divergence implies Δh=0. With Ψ=−M S p/α the second equation becomes (Δ−C)Ψ=−C h. (We assume α>0.) Write Ψ=h+q, so Δh=0 and (Δ−C)q=0. Its decaying k-mode has exponent m=√(k²+C). The scalings p=0 and ∂_z p=0 are exactly Ψ=0 and ∂_z Ψ=0. Thus the solution operator Ψ/h depends on C and the partition, not the remaining material parameters.

The vertical equation gives w″−k²w=d′−h′/G. Since v=(w′−d)/k, zero shear gives w″−d′+k²w=0 at the boundary, so h(0)=−2Gk w(0). The two interior coefficients of d are d_h=βh(0)/M and d_q=−(1−β)q(0)/M. With a=(d_h−h(0)/G)/2, a decaying solution is

    w(z)=b exp(−kz)+a z exp(−kz)−m d_q exp(−mz)/(m²−k²).

Its derivative at zero is −k w(0)+a+m d_q/(m+k). The boundary normal stress is σ_zz=h+2G(w′−d), giving exactly

    σ_zz=(1−Gβ/M)h(0)+[2G(1−β)/M]·k/(m+k) q(0).

For variable drainage the Fourier mode reduction is only used for the constant-coefficient interior and zero shear, not to diagonalize the patch conditions. In physical horizontal operators write Λ=√(−Δ_horizontal) and Λ_C=√(Λ²+C). Solve the scalar mixed problem for Ψ̃ with harmonic h̃ having trace Λw, homogeneous Ψ̃/flux on the prescribed patches, and (Δ−C)Ψ̃=−C h̃. Then (h,q)=−2G(h̃,q̃), where q̃=Ψ̃−h̃. The full coupled normal surface map is

    σ_zz=−Z_u Λw−2(Z_u−Z_d) Λ/(Λ_C+Λ) q̃|_(z=0).

This gives the claimed parameter reduction for any partition with the stated homogeneous hydraulic boundary conditions. In the localized half-space energy formulation, w∈Ḣ^(1/2) gives h̃∈L² by integrating exp(−2kz); the coercive positive-C scalar weak problem with zero trace on the drained part then defines Ψ̃ uniquely. The trace q̃ of the difference can be used in Ḣ^(−1/2) locally or by testing smooth data; the multiplier Λ/(Λ_C+Λ) is bounded, vanishes to first order at zero, and is bounded at high frequency. The decaying k=0 plane mode is not an extra measured input in this localized continuous Fourier setting. Standard mixed normal/contact uniqueness in the corresponding coercive weak class follows directly from the energy identity: at zero imposed mechanical data the drained elastic energy equals α∫p d; the storage equation tested by p gives α∫p d=−c∫p²−(κ/s)∫|∇p|²≤0, so both fields vanish up to excluded rigid modes. The reduced map is all that enters such a contact problem, so its mechanical solutions agree at the boundary.

## What breaks the alias

For a wholly drained boundary q̃|=−Λw; for wholly sealed q̃|=−Λ_C^(−1)Λ²w. With a single Fourier mode incidence, the normalized impedances −σ_zz/(k w) are respectively

    Z_u−(Z_u−Z_d)·2k/(m+k),
    Z_u−(Z_u−Z_d)·2k²/[m(m+k)].

They agree for the pair under either geometry, as under mixed drainage. A *tangential* displacement observation is distinct: v=(w′−d)/k, so v(0)/w(0)=1−Z/(2G), where Z=−σ_zz/(k w). At uniform drainage the same normal input with nonzero k,w gives different v/w for the two materials. Independently known G would also break this explicit pair. No claim is made for bulk pressure measurements, actuated hydraulic inputs, thin samples, contact-area changes that invalidate the equations, or material parameters not remaining fixed under a change of boundary conditions.

Run `python3 check.py | cmp - replay.txt` for the exact rational constitutive and mode example. The script does not simulate a mixed-contact experiment; the operator derivation above is the evidence for arbitrary partitions.
