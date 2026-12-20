# Exact logarithmic flow through a particulate checkerboard

Author-checked theorem for actual no-slip Stokes flow around spheres, not an independently reviewed paper or laboratory result. It justifies a coupled granular-to-Brinkman corner limit rather than assuming that [the continuum checkerboard asymptotic](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c4a76125a2bcd8dc1ac05a82dbadc5a95276dbfb/logarithmic-brinkman-checkerboard/README.md) and a fine-particle limit can be interchanged. The local capacity joining follows the [saturated sphere analysis](https://github.com/SHIN09-git/microstructure-transport-limits/blob/cd12e0c46043c36c7fee85909a5f414fde100a7f/saturated-sphere-capacity-electrical-split/README.md), but its separated-topology theorem does **not** cover touching checkerboard corners.

Let E be the odd checkerboard of four squares in the unit x,y-torus, extruded in z, and initially no solid elsewhere. On a compatible cubic grid of pitch ℓ, center a no-slip sphere of radius r=ℓ² in each cell of E a fixed number of meshes away from its planar interfaces; the discretization is chosen symmetric under checkerboard rotations combined with half-period translations and under z reflection. Use periodic steady Stokes flow with unit viscosity. For in-plane unit forcing the microscopic mobility satisfies

    k_ℓ ∼ ℓ log(1/ℓ)/(3π²).

All solid balls are detached and their total volume tends to zero; this is not the earlier fixed-volume bidisperse packing model. The unresolved-free-grain limit does not amount to geometric disconnection of the actual pore.

## Fixed-flux principle and microscopic local capacity

The sphere domain is periodic with no slip. Extend velocities by zero inside spheres; then they are H¹ and solenoidal on the full torus, and the original dissipation equals the integral of the squared full gradient. By the stated symmetries the in-plane mobility is scalar and decoupled from the third direction. Write F_ℓ for the minimum dissipation at mean e_x, so k_ℓ=1/F_ℓ.

For any such velocity of energy F, let U_Q be its full-cell mean on each sphere-bearing cube. The exact radius-r no-slip Stokes sphere capacity is 6πr. In each cell select a least-gradient-energy dyadic annulus among order |log ℓ| shells at distances between ℓ^(7/4) and ℓ^(5/4) from the center. Join the microscopic field to its shell mean at this radius by a cutoff and a solenoidal annulus correction. The correction's divergence has zero mean because the field's flux into the sphere is zero; its gradient cost is controlled by the selected-shell gradient energy. Using capacity inside these disjoint neighborhoods therefore bounds the sum of 6πr times squared shell means by (1+o(1))F. The cell Sobolev estimate bounds each squared mismatch between shell and cell means by Cρ_Q^(-1) times cell gradient energy, with ρ_Q≥ℓ^(7/4). After weighting by r the total mismatch cost is at most C r/ℓ^(7/4) F=o(F), so the same lower bound holds with U_Q instead of shell means. Cube Poincaré for the difference between the velocity and its stepwise cell means costs O(ℓ² F) in squared L² norm. Consequently

    (6π/ℓ) ∫_(occupied full cells) |v|² ≤ (1+o(1)) F.

The factor comes from r/ℓ³=1/ℓ. The error is relative, not based on choosing a fixed flux independent of the limit. Averaging the in-plane velocity over z weakens the left side by Jensen and gives a two-dimensional stream function u with the same x,y mean and with ∫|D²u|²≤F. Use in that two-dimensional inequality any subset of E with mesh-scale clearance, whose full z columns have occupied cells.

## Lower bound on the fixed-flux energy

The trial below gives F_ℓ=O(1/(ℓ log(1/ℓ))). In each penalized corner sector discard small fixed angular margins so its inner sector width is θ<π/2. For annuli between inner radius ρ=√ℓ and fixed small outer radius R, these sectors lie far more than ℓ from the interfaces and therefore qualify for the microscopic capacity estimate. At radius R their means are within O(1/√log(1/ℓ)) of the means of the surrounding squares, using a fixed connected interior part containing the trimmed arcs. In the inner disc B_(2ρ), a fixed positive E fraction with mesh clearance also has gradient energy bounded by CℓF. Poincaré on the gradient, using that fraction to control its mean, gives total disc gradient energy ≤C(ℓ F+ρ² F)=O(1/log(1/ℓ)). Thus all sector circle means at ρ are within o(1) of a common disc mean.

Radial Cauchy–Schwarz gives ∫_E |∇u|² in these trimmed annuli at least θ/(2 log(R/ρ)) times the sum of four squared lifted corner jumps up to o(1). That squared sum is at least 1 for mean e_x, as in the checkerboard charge computation. Multiply by 6π/ℓ from the microscopic inequality. Since log(R/ρ)∼(1/2)log(1/ℓ), then taking θ↑π/2 gives liminf ℓ log(1/ℓ) F_ℓ≥3π².

## Matching upper trial

Take the logarithmic stream-function trial from the continuum checkerboard proof with inner radius δ=√ℓ log(1/ℓ); its Hessian energy is O(δ⁻²) and its E-gradient energy is (π/2+o(1))/log(1/ℓ). Its gradient and Hessian in a corner annulus of distance s≥δ are bounded respectively by C/s and C/s²; it can be chosen smooth with the analogous next derivative bound. The three-dimensional trial velocity, constant in z, is solenoidal. Evaluate it at each sphere center, freeze to that value on a local radius ρ_j comparable to ℓ^q with 1<q<2 by an annular solenoidal join, and insert the scaled exact translating-sphere corrector there, cut off solenoidally before the outer join. This produces no slip on every sphere. The correction is supported in a disjoint ball, and extending the resulting field by zero in each sphere preserves its mean exactly: each local difference from the original trial is solenoidal with compact support, hence has zero vector integral.

For clarity, the cost per local join to the smooth ambient velocity is O(ρ_j³ sup|∇v|²) in its ball; the truncated tail of each sphere corrector costs O(r²/ρ_j)|v(center)|². The sum of the former is O((ρ_j/ℓ)³ δ⁻²)=o(1/(ℓ log(1/ℓ))). The sum of the latter is a factor O(r/ρ_j)=o(1) times the capacity sum. The unchanged ambient strain energy O(δ⁻²) is lower order. To compare the capacity sum with the continuum E-gradient integral, Riemann errors and the removed interface collar are O(ℓ/δ) in the unweighted squared-velocity integral: integrate the bound |v||∇v|≤C/s³ in each planar corner with a fixed z period, and use |v|²≤C/s² for mesh-width interface strips (or sum dyadic annuli). This error is o(1/log(1/ℓ)). Thus the capacity cost is

    (6π/ℓ) [(π/2+o(1))/log(1/ℓ)].

This proves the upper fixed-flux coefficient 3π², matching the lower bound. Taking the reciprocal gives the claimed true-sphere permeability rate.

Run `python3 check.py | cmp - replay.txt`. It checks the scale hierarchy and coefficient arithmetic in exact rationals. No microscale PDE simulation or sediment measurement is used.
