# A pre-failure conservative-compatibility bound for the published FRP traction surface

Author self-check. This arithmetic and geometric audit uses the rounded fitted envelope in Table 2 of [Joki et al. (2020)](https://doi.org/10.1016/j.engfracmech.2020.107274), not the raw [delamination records](https://doi.org/10.5281/zenodo.4280500), apparatus, or FE inverse fit. The published model deliberately has irreversible damage state (Eqs. (6)–(7)); we test **only** a hypothetical memoryless potential surrogate of its scalar envelope. It does not prove the paper's history-dependent model erroneous. This goes beyond the [terminal-work incompatibility](../cohesive-published-frp-potential-audit/README.md) because the obstruction occurs at a specific small nonterminal opening and compares against magnitude over an entire angle arc.

Use polar coordinates (r,θ) of the **local displacement jump**, not prescribed machine drive or an external fracture phase angle. Let w_0(r),w_90(r) be the integrals of the piecewise linear axial traction envelopes in the two table columns up to the same radius r. For any single-valued differentiable potential matching these two radial works up to that radius,
     
    w_90(r)−w_0(r)=r ∫_[0,π/2] T_θ(r,θ)dθ,
    (1/(π/2))∫_[0,π/2] |T_θ(r,θ)|dθ ≥ 2|w_90−w_0|/(πr).

The symbol T_θ is the angular component in **opening coordinates**, not the paper's tangential traction component treated in isolation. At r*=0.04931 mm, rational integration gives the required mean angular magnitude **>23.484 MPa**.

## Conservative bound from the tabulated magnitude envelope

Assume a row-consistent nonovershooting interpolation of the tabulated effective magnitude Ω(r,θ) between adjacent angle columns: each strip interpolates between neighboring row knots, and after the row-4 line in a strip the predictions lie within the envelope of the relevant rows 4–6. This includes ordinary linear interpolation in row-connected cells or interpolation of each tabulated column followed by angle interpolation. The source says the grid is interpolated linearly, but we do not assert details of its unpublished element implementation beyond this explicit interpolation assumption.

For 0°≤θ≤58°, every row-4 knot is at r≤0.0416 mm, so r* has already passed that line and Ω≤2.0816 MPa (maximum of rows 4–6 across the first four columns). Over 58°≤θ≤90°, Ω≤45 MPa, the maximum at any tabulated vertex; this bound knowingly overestimates much of that strip. Consequently the average available **total magnitude** under these bounds is at most
     
    (58·2.0816+32·45)/90 <17.342 MPa.

Even if a hypothetical conservative surrogate could point its entire force in the angular direction at each state, this is too small. Some point of the arc must exceed the stated radial-angle magnitude envelope by **>6.14 MPa** if the surrogate fits the two axial works exactly. Conversely if the above magnitude envelope is honored everywhere, errors in the two radial works up to r* must sum in absolute value to **>0.475 N/mm**. These inequalities permit any spatial variation of the direction and do not assume the fixed elastic direction Kx. They diagnose a necessary cost of replacing the published fitted response by this restricted model class, not an observed angular traction, test uncertainty, or physical impossibility for a history-dependent law.

Run `python3 check.py | cmp - replay.txt` for the exact rational work primitives and a rational Machin bound on π. Only the two needed axial fitted envelopes and relevant row/angle extrema are used. A useful subsequent test would compare published inverse models that explicitly include nonproportional paths, bridging/friction or independently measured angular work; the bound by itself does not rank those mechanisms.
