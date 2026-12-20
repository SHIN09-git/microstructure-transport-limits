# A single unknown series resistance extends MIEC aliasing beyond equal contact totals

Analytic note, author self-check. The [unequal-total classification](../miec-proportional-contact-classification/README.md) and [equal-total continuum](../miec-equal-total-continuous-alias/README.md) assume a known or removed additive series impedance. Here a common nonnegative **real series resistance** R_s, independent of thickness and frequency within each specimen series, is unknown. The same homogeneous electroneutral two-rail model otherwise holds. This represents only one simple calibration nuisance; no conclusions are made for arbitrary parasitic frequency responses, real electrode chemistry or experimental accuracy.

## Exact positive-contact family with unequal totals

Fix S=σ_i+σ_e and ρ=C/k, where k=σ_i σ_e/S. Choose effective Robin lengths λ_L,λ_R>0 with Λ=λ_L+λ_R and two contact-driving numbers b_L,b_R with d=b_R−b_L≠0. For a candidate bulk carrier fraction f=σ_i/S∈(0,1), set k=S f(1−f), and construct physical parameters by
```
Δ= S d/sqrt(k);          a= S b_L/sqrt(k);
I = Λ+f Δ;              E = Λ−(1−f) Δ;
ℓ_i^L = λ_L−f a;        ℓ_e^L = λ_L+(1−f)a;
ℓ_i^R = I−ℓ_i^L;        ℓ_e^R = E−ℓ_e^L;
C=ρ k;                  R_s=R_*−(2f−1)Δ/S .
```
Restrict f to values for which contact lengths and R_s are all nonnegative. Pick strict margins to obtain an open interval with all four contact lengths positive. Across all those f values, the measured impedance Z_H(s)+R_s is **exactly identical for every thickness and every frequency**, although I≠E, partial conductivities, chemical capacitance and both contact splits in general change. R_s is one common constant for all thicknesses of each hypothesis, not a free parameter per specimen.

### Proof

Write J for total current, w=u_i−u_e, and W=sqrt(k) w/J. The modal PDE is W''=sρ W. The rail contact drops yield W(0)−λ_L W'(0)=b_L and W(H)+λ_R W'(H)=b_R. (Here λ_L=(1−f)ℓ_i^L+fℓ_e^L, and similarly right.) Their common impedance is
```
Z_H(s) = H/S + P_T + b_L W(0)/λ_L + b_R W(H)/λ_R ,
```
where P_T is the sum of the per-side parallel combinations of the two physical contact resistances. To see the signs, at the left D_L=(ℓ_i^L−ℓ_e^L)/S=−b_L/sqrt(k), at the right D_R=(ℓ_i^R−ℓ_e^R)/S=b_R/sqrt(k). The charged mode adds -k D_L w(0)/(λ_L J) and +k D_R w(H)/(λ_R J) to the common drop, as follows by eliminating the two rail currents. At DC the affine solution has W'=d/(H+Λ), yielding
```
Z_H(0) = H/S + P_T + b_L²/λ_L + b_R²/λ_R − d²/(H+Λ).
```
But exact parallel DC rail conductance also gives
```
Z_H(0) = (H+I)(H+E)/(S(H+Λ))
       = H/S+Λ/S+(2f−1)Δ/S−d²/(H+Λ).
```
It follows that R_s+P_T=Λ/S+R_*−b_L²/λ_L−b_R²/λ_R, fixed across f. All other terms of the response are already fixed by the normalized chemical boundary problem. This proves the identity.

Example with all resistances positive: S=ρ=1, λ_L=3/5, λ_R=7/10, b_L=1/10, b_R=3/20, R_*=1/10. For f=1/2 vs 1/5, chemical capacitances are 1/4 vs 4/25, I−E=1/10 vs 1/8, and R_s=1/10 vs 7/40. The construction can be chosen away from both the equal-total case and the earlier proportional-contact exception.

## Controls and limitations

If R_s is actually known and common to candidates, changing f within this constructed family changes the impedance only by the **same frequency- and thickness-independent constant** (2f−1)Δ/S. For fixed nonzero d this constant is strictly monotone in f up to a known sign, because (2f−1)/sqrt(f(1−f)) is strictly increasing. Thus a genuine independent series calibration removes this family's ambiguity when d≠0. The algebra is not a proof that every experimental four-terminal wiring achieves that calibration or that all other nuisance parameters disappear. As d→0 at fixed interior f choices, the zero-series spectra become uniformly O(|d|) apart even with unequal I,E and order-one differences in partial conductivities and capacitance. This gives an explicit ill-conditioned limit already in the small model.

## Replay

`python3 check.py | cmp - replay.txt` checks exact rational construction, the DC reciprocal identity, and full separate carrier boundary solves on a synthetic matrix of thicknesses and physical frequencies. An extra check verifies the same constant offset for the spectra when series contacts are removed. No measured sample data or external circuits are included.
