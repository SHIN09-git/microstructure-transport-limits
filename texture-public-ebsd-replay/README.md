# Replay of cubic pole-figure conditioning on a public MTEX orientation slice

Research draft, author self-checked; no independent review. This uses a **public orientation file**, not simulated source orientations or newly collected XRD data. We synthesize the pole figures from that orientation file, then apply controlled artificial coverage/calibration changes. The severity numbers below are a file-specific numerical demonstration, **not instrument error estimates**, and no measured stiffness is inferred. The underlying [whole-figure formula](../texture-pole-figure-count/README.md), [incomplete-figure ghost](../texture-incomplete-pole-figures-no-go/README.md), and [cutoff conditioning](../texture-incomplete-bandlimit-exponential/README.md) are proved separately.

## Source, transformation and reproducibility

Source: [MTEX Contributors, mtex-data, EBSD/3dData/S00.ANG at f7ae0ba795fa5d5a54db7edbac71d4b02bc26a3d](https://github.com/mtex-toolbox/mtex-data/blob/f7ae0ba795fa5d5a54db7edbac71d4b02bc26a3d/EBSD/3dData/S00.ANG), repository [CC BY 4.0 license](https://github.com/mtex-toolbox/mtex-data/blob/f7ae0ba795fa5d5a54db7edbac71d4b02bc26a3d/LICENSE) ([license text](https://creativecommons.org/licenses/by/4.0/)). Source blob c6b86b026d2455244c88f1bcd476e517abf6e6ca, raw SHA256 682775e71b79483e5320142358957e1d0f71b1dc7cb0bb4d7d26249aa65c7ae4. This slice header reports “Iron bcc (old)” and the cubic symmetry code 43, one listed phase. We use it as a public orientation sample, with no claim about its full specimen history. It contains 1,400 numeric rows; retain 1,058 with nonnegative confidence index in the seventh numeric field and a nonzero Euler triple. The phase column in this extract is 0 throughout, so it is not used to infer the indexing status. The 1,058 Bunge triples at the source's integer 10^−5 rad precision are included compressed as a **derived excerpt** inside the checker; no raw scan geometry, confidence values, or additional files are copied. Equal row weights, no grain reconstruction or spatial independence assumption. We use the active crystal-to-sample rotation R_z(φ₁)R_x(Φ)R_z(φ₂), the transpose of the passive Bunge coordinate conversion; no additional vendor sample-axis correction is assumed.

Synthesize exact all-sphere pole moments by applying each of the 24 proper cubic rotations to the chosen normal, then the sampled orientation. The direct orientation average of the cubic fourth harmonic has Frobenius norm 0.319208 in this coordinate convention. Full sphere normalized moments from every tested hkl reproduce this direct tensor to better than 10^−8 relative in the numeric checker; this is an algebraic cross-check, not independent specimen data.

## Controlled truncation and weighting

| Crystal normal | K₄ | Retained pole mass for belt | Relative tensor error: naive belt-only | Relative error: artificial weight |
|---|---:|---:|---:|---:|
| [100] | 0.4000000 | 0.6005 | 0.5765 | 0.000042 |
| [110] | −0.1000000 | 0.5670 | 2.4039 | 0.000178 |
| [111] | −0.2666667 | 0.5600 | 0.9306 | 0.000078 |
| [13,8,0] | 0.0015399 | 0.5395 | 140.8660 | 0.012739 |
| [34,21,0] | 0.0002241 | 0.5397 | 968.9541 | 0.087428 |

The “belt-only” column keeps only |u_z|≤0.55 and renormalizes as if those poles were the entire sphere. It is a deliberately wrong baseline, not a comparison to a trained ODF inversion. The “artificial weight” column uses **complete** coverage but a deterministic intensity multiplier 1+10^−4 P₄(u_z), followed by renormalization. In this check the [34,21,0] geometry amplifies that small imposed bias to 8.74% of the direct fourth-harmonic tensor norm, while [100] has 0.0042% relative error. Those rows are virtual directions even if a corresponding usable reflection is too weak, inaccessible or extinct in an actual setup. The scan itself did not measure this distortion or any pole figure in the table. Relative errors are of an orientation harmonic, not of elastic modulus.

Run python3 check.py | cmp - replay.txt with NumPy. The checker embeds only the small required source-derived orientation table, so no network is needed for replay.