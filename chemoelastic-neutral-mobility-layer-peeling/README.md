# The neutral clamp identifies unknown finite radial mobility layers before swelling-profile inversion

Author-side check only, no independent review, experimental validation or priority claim. The spherical forward transfer is classical; see Madariaga and Salazar [J. Appl. Phys. 2007](https://doi.org/10.1063/1.2735414) for thermal-wave quadrupoles. Here a particular exact peeling formula closes the mobility-calibration requirement of the [three-clamp electrochemical inverse](../chemoelastic-three-clamp-profile-inverse/README.md) and its [layered extension](../chemoelastic-layered-mobility-log-resolution/README.md). The neutral spring s=4G gives H=L I independently of β. L, R, G and flux normalization are known, and the absolute neutral chemical transfer is isolated from contacts. Mobility is unknown positive piecewise constant with a finite number of radial layers, merging adjacent equal values. All data here are exact for real positive Laplace p.

## Peeling step

At an exposed radius b define physical per-area admittance Y_b=m(b−)y'(b−)/y(b), extracted from the inverse of the neutral potential per inflow transfer using the known surface/volume factor. The regular interior solution of (r²m y')'=(p/L)r²y is positive with positive derivative if normalized positive at the origin: integrate the equation from 0, then use continuity and conserved flux at interfaces. Admittance is therefore well-defined. Let m be the outermost mobility, κ=√(p/(Lm)), and a the next interface (a=0 if there is no interface). In (a,b), z=r y solves z''=κ² z and set Q_b=(Y_b+m/b)/(mκ), reflecting logarithmic derivative of z. Then

    m = L [lim_{p→∞} Y_b/√p]²,
    ρ_b=(1−Q_b)/(1+Q_b)=ρ_a exp(−2κ(b−a)),
    b−a=−lim_{p→∞} log|ρ_b|/(2κ).

For a>0, use flux continuity to compute Q_a=(Y_a+m/a)/(mκ), where Y_a denotes the inner physical admittance. Its high p limit is √(m_in/m), with m_in the next layer. Accordingly ρ_a tends to a nonzero constant because adjacent equal mobilities were merged. At the origin z(0)=0 gives ρ_a=−1, again nonzero. These leading statements follow by induction from the regular core z proportional to sinh(κr); if the inner Q has a finite nonnegative limit, its reflection remains bounded and propagation across a fixed positive layer thickness yields Q_b→1. This simultaneously proves the first displayed limit and validates the log formula in every layer. There is no exact cancellation of the first adjacent unequal jump at high p.

If b−a=b, the remaining material is the central uniform layer and the recursion stops. Otherwise recover for every p

    ρ_a=ρ_b exp(2κ(b−a)),  Y_a=mκ(1−ρ_a)/(1+ρ_a)−m/a.

At a>0 this is legitimate because y and flux are positive and the right-hand logarithmic derivative is finite positive. Recursing recovers all layers and their mobilities. With them known, the two additional elastic settings recover β up to global sign by the earlier calibrated inverse. This is exact uniqueness; the extraction of exponentially small reflected signals and their re-amplification make the procedure potentially ill-conditioned. If L is also unknown but absolute neutral transfer is valid, its low-p residue gives L in the known total-mass normalization (constant chemical mode), before this peeling step. Unknown series integrator or independent contact transfer is not accepted by that argument.

Run python3 check.py and compare stdout with replay.txt. High-precision decimal replay of a fixed two-layer geometry validates the stripping algebra and illustrates the asymptotic thickness limit; no numeric proof is used for uniqueness.
