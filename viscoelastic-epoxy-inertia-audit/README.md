# Can nonnegative quadratic inertial softening reconcile the raw epoxy sweeps?

Author self-check and conditional reanalysis, not a diagnosis or calibration of an instrument. Data credit: Mahdi Tayyebati [DTU 10.11583/DTU.34023324](https://doi.org/10.11583/DTU.34023324), CC BY 4.0 and [immutable upstream exports](https://github.com/MahdiTBT/sgw-tts/tree/ceb1bdecac993c671e609a3f28a68c9b01ef80ec/new_method/Data). Compare the [uncorrected whole-sweep certificates](../viscoelastic-epoxy-whole-sweep-certificates/README.md) and the separately modeled [temperature-drift perturbation](../viscoelastic-epoxy-temperature-drift-audit/README.md); this note does not combine the nuisance mechanisms.

Allow a nuisance parameter I≥0 per sweep such that observed storage is modeled as stationary passive material storage minus I f², and observed loss as unmodified stationary passive loss. This deliberately tests only a common signed quadratic storage bias within the sweep, not a realistic calibrated fixture model. There is no upper cap on I in the original minimization; the proof obtains an upper bound from the data and the small error assumption. No hardware knowledge is needed for the conditional result. f is the printed frequency in Hz, so I's units would be MPa/Hz² in this convention.

| Nominal setpoint | Lower e* with inertia | Upper e* with inertia |
|---|---:|---:|
| 25 °C | 13.14% | 13.21% |
| 85 °C | 10.95% | 11.02% |
| 95 °C | 2.19% | 2.26% |
| 105 °C | 17.92% | 17.99% |

The ≥19.14% uncorrected lower bound at 105 °C and ≤17.99% corrected upper bound imply the enlarged model improves the best attainable boxes there by at least 1.15 percentage points, but still demands a substantial discrepancy. At 25 and 85 °C there is no comparably resolved improvement. Neither the direction nor magnitude of actual instrument artifacts is identified; other potential errors, covariance, true temperature drift or nonstationarity are not excluded.

## Verification of lower bounds through arbitrary positive spectra

Let g=Cmat+I z denote the vector of modeled storage and loss, z=−f² on storage coordinates and zero on loss, and d the observed positive vector. For a feasible error e≤U (the reported upper bound; elsewhere the lower statement is automatic), pick the last two rows with frequencies f<g0 and observed storage s,t and loss l,m. The corrected material storage difference is at least (1−U)t−(1+U)s+I(g0²−f²). The two-point Pick determinant bound forces that difference to be ≤((g0−f)/sqrt(f g0))(1+U)sqrt(lm). Using sqrt(f g0)≥f and sqrt(lm)≤(l+m)/2 gives a wholly rational **upper bound** I_max. The checker uses slightly rounded-up positive ceilings on I_max. No measured-modulus ordering assumption is made.

Use the prior grid approximation with componentwise relative error ≤ρ=1089/2097152 to approximate only Cmat by a positive grid-mode, spring and dashpot combination. The rational witness v is nonnegative on the cone of those columns and also on z. If the actual g is within ±e·d componentwise of d, the grid approximation to g adds an error whose absolute terms are bounded by ρ ((1+e)d−I z) because the original material response is nonnegative. Consequently necessity is

    e ≥ [−v·d/D − ρ(1+I_max T/D)]/(1+ρ),
    D=sum_i |v_i| d_i,    T=sum_storage_i |v_i| f_i².

This follows by upper-bounding the same nonnegative grid inner product by v·d+ e D+ρ ((1+e)D+I_max T). Model columns and fixture column signs are checked exactly, with per-term downward rounding at rational integer scaling for the large grid. The upper bound lists an explicit nonnegative inertia and passive grid mixture, verified against every component of every chosen sweep by rational arithmetic. Numerical optimization is only a search for witnesses; no approximate solver is trusted for bounds.

Run `python3 check.py | cmp - replay.txt`. An optional path to the fixed upstream checkout verifies all decoded field values against source. Positive rates are unrestricted in the theorem, and spring, dashpot and inertia are permitted at no cost; the conclusion is not a claim about real uncertainty or changes to the original SGW-TTS analysis.
