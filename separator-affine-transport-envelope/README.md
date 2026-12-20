# How much transport can affine separator compression explain?

Analytical and source-table check, author self-check. [Lagadec, Zahn and Wood](https://doi.org/10.1149/2.0041809jes) report geometry and connectivity changes when separators are mechanically compressed; [Kücher et al.](https://doi.org/10.1149/1945-7111/ade47b) measure ionic response under compression and temperature changes. We isolate a **pure affine, phase-preserving** null model, not a constitutive law for an actual separator.

## Sharp transport and resistance envelope

Start from any periodic scalar conductivity field a(x)≥0, or a finite rectangular slab with ideal equipotential electrodes on its top/bottom and other faces insulating or periodic. Apply ((x_\perp,z)↦(x_\perp,λ z)), 0<λ≤1, transporting phase labels with that map without changing their local scalar conductivity. In the same through-plane experiment before and after,
     
     λ² K_z(1) ≤ K_z(λ) ≤ K_z(1).
     
For periodic in-plane directional conductivity, (K_x(1)≤K_x(λ)≤λ^{−2}K_x(1)). These also hold for the reciprocals of the corresponding diagonal resistivities (zero mean current in the other directions). For measured area resistance, fixed lateral area gives (lambda≤[L(λ)/K_z(λ)]/[L(1)/K_z(1)]≤1/lambda) if K_z(1)>0. A change outside the interval cannot be caused by passive affine distortion alone. It does not identify what else occurred. If the same scalar fluid conductivity multiplies the pore field, normalize by that separately measured multiplier before comparison.

Pull back the physical potential with unit z gradient, rescaling the corrector by λ. For t=λ² the normalized conductance is
     
     F(t)=inf_φ ∫ a [(1+∂_zφ)²+t|∇_⊥φ|²].
     
The correction is zero at slab electrodes, or periodic in a cell. Comparing the forms at t and 1 gives the inequality. For in-plane periodic loading, the horizontal coefficient stays one and the vertical derivative carries λ⁻². For prescribed mean vertical flux a Piola pullback gives (inf_{mean j=e_z}int a^{-1}(|j_z|²+λ^{−2}|j_perp|²)) over divergence-free periodic reference flux. For mean horizontal flux the pullback mean scales by λ; rescaling the trial back to a unit horizontal mean yields coefficients 1 horizontally and λ² vertically. This proves the reciprocal bounds. Degenerate phases follow by monotone approximation a+ε.

Straight vertical pore channels attain the upper endpoint exactly. An insulating laminate with conducting layers tilted through an angle φ above horizontal has through-plane conductivity proportional to sin²φ; after compression the ratio is (lambda^2/(cos^2φ+lambda^2sin^2φ)), approaching λ² as φ↓0. The latter family's baseline through-plane conductivity tends to zero; this is a sharp universal ratio, not a prediction of a large absolute loss for a specified separator.

## Straight-column area improves the lower bound

The concave nondecreasing F(t) tends at t↓0 to the average H of columnwise harmonic means ([∫_mathrm{column} a^{-1}dz]^{-1}), using probability-normalized lengths and 1/∞=0. For the lower bound use independent one-dimensional Cauchy–Schwarz in every vertical column. For bounded positive a, build the minimizing one-dimensional column corrector with derivative H(x)/a−1, then smooth horizontally at fixed small scale before taking t↓0; remove the smoothing afterward. For a with zeros the upper follows by monotonicity in a+ε and dominated convergence of those harmonic means, and the lower still holds directly. Correctors vanish at both ends in the slab, so the same argument applies there. In the periodic zero-transverse-flux interpretation, allow a free transverse macroscopic gradient in the potential minimization; after rescaling it in the same way as the corrector, the form remains concave in t. Its t-limit is unchanged because the per-column lower bound holds and the same upper trial has zero transverse macro gradient. Thus in either case
     
     K_z(λ) ≥ λ² K_z(1)+(1−λ²)H .
     
For an insulating solid and uniform pore liquid σ, H is exactly σ times the area fraction of entirely open straight vertical columns. This is one low-cost image statistic, not a claim that those columns are common. Use registration and confidence margins before taking a measured column as provably open.

## Source-table example, not an experimental validation

[Permatasari et al. (2025), §§2.1–2.2 and Table 3](https://www.sciencedirect.com/science/article/pii/S0378775325011140) specify initial porosity 0.50, impose the thickness and solid-volume porosity relation, and model normalized electrolyte conductivity as ε/τ (Eq. 17). Their compressed-model porosity is not held fixed, so these outputs were not expected to obey a pure label-preserving affine law. We use their reported numbers only to quantify departure from that null; we did not rerun TauFactor or their battery solver.

Nominal effective-conductivity ratios, relative to each structure's uncompressed row:
     
     thickness ratio   affine floor       foam       nonwoven       stretched
          0.95             0.9025        0.9255        0.8696         0.9038
          0.85             0.7225        0.7952        0.5683         0.6981
          0.65             0.4225        0.4308        0.2077         0.2525
     
With ±0.005 rounding allowances on the printed compressed porosities and all printed tortuosities, holding the designed ε₀=0.50 fixed, the three nonwoven rows and the 15%/35% stretched rows are strictly below the floor. The 5% stretched and 35% foam rows can straddle it after rounding. Using their explicit solid-volume equation rather than rounded compressed porosity preserves the five strict exclusions. If instead one **postulates** a uniform scalar reduction ε(λ)/ε₀ of the entire affine pore conductivity (not actual pore deletion), only the 15% nonwoven row remains robustly below the floor after dividing out that multiplier. The latter is a different null model, not a causal decomposition.

Run `python3 check.py | cmp - replay.txt` for exact rational rounding intervals and sharp tilted-layer examples. In real data control wetting, local electrolyte conductivity, contacts, pressure history and measurement uncertainty. The result does not predict safety, fatigue or cell lifetime.
