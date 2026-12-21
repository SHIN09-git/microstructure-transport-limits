# Matched-cut spectral twins retain divergent kinetic contrast at fixed mean free path

Research stage, author-side derivation. Use the exact [matched-port, matched-cut logarithmic-power family](../ct-spectral-twins-matched-cut/README.md), coarse side n≡50 mod 100, normalized specimen size one. In the [diffuse-wall, isotropic Poisson random-flight model](../ct-log-spectrum-kinetic-transmission/README.md), their kinetic transmission ratio diverges at least as a constant times n/log n for every **fixed** positive mean free path lambda, including no bulk scattering. A more explicit joint lower scaling is
```
G_A/G_B >= c exp(−1/lambda) n / (1+log n+1/lambda)
```
for all sufficiently large n, with constants independent of lambda and exp(−1/infinity)=1. This proves a genuine kinetic nonidentifiability trend even with pointwise matched inlet/outlet masks and matched true axial minimum area, and does not assert >10 at 500³ for this kinetic pair, or matching transport in the unproved simultaneous vanishing-mean-path regime. The model is ideal diffuse-wall linear isotropic scattering, not a laboratory catalyst result.

## An admissible one-bounce subnetwork gives a linear-waist lower bound

Use coordinates r=1−x from the right exterior wall. In A, the narrow central two-voxel wall strip of depth w=1/n has pore width w. A distance j coarse rows from this waist the pore width is at least min(floor(22n/125),1+12j)/n up to the two ports, where it is 1/2. Consider the reflecting x=1 wall patch Gamma lying in the middle half of the waist and the middle half of the y pore interval (so |Gamma|=b w/4, b=33/50). From any gamma on this patch, choose directions separately towards each reservoir with inward-x slope u between 1/20 and 1/10 relative to |v_z|, and y-slope v between −1/10 and 1/10. Every such segment stays inside A up to the selected reservoir. Indeed at vertical distance d≤2/n it moves laterally at most .2/n, smaller than the common rightmost open width; farther along, the row index distance is at least n d−2 and the admitted width is bounded below by a fixed outward fan until its cap (or the wide ports). For example when d≥3/n this gives admitted width at least min(.17,4d) for large n, and for 2/n<d<3/n the common width still exceeds .1d. The y clearance in the middle half is b/4>.1. These paths use only the flat right wall at Gamma and exit without another wall collision. Their segment lengths are all <1 for n≥150.

The cosine outgoing density from this x-normal wall, in such slopes over either z hemisphere, is u/[pi(1+u²+v²)²]. Its mass over the selected rectangle is bounded below by a fixed c0>0. First-event survival gives at least p0=c0 exp(−1/lambda) direct ray probability from any gamma∈Gamma to **each** reservoir. In the reversible energy keep only these boundary-to-boundary links from Gamma to each reservoir. If the trial potential on Gamma is q, it contributes at least p0(q²+(1−q)²) per unit wall area, hence G_A≥ p0 |Gamma|/2. This is a two-leg path through a diffuse wall event, not a false claim a straight ray can use a wide acceptance angle through a waist adjacent to an exterior wall.

## The long narrow sleeve still limits B

B has a pure width-w entrance sleeve after its small port chamber, of length ell bounded below by a positive fixed number independent of n. By fixing the trial value in the lower port chamber and using the [collapsing-to-reservoir identity](../ct-spectral-twins-matched-ports/README.md), its upper-energy calculation is unchanged. Insert a=w/ell into the [kinetic sleeve bound](../ct-log-spectrum-kinetic-transmission/README.md):
```
G_B <= 2 b ell a²(log(1/a)+5/6)
     + 2 w ell (4a/pi) + wb(2a) + 16 b w²/(pi lambda).
```
Here b fixed, ell bounded away from zero, and w=1/n, so G_B≤Cw²(1+log n+1/lambda). Divide by the lower prism wall-network bound. B has a genuine positive transmission from its continuous full-depth slit.

The argument uses no common lower bound on the physical cut value as n increases: the matched value is b/n. It does not show that a fixed positive minimum feature size permits unbounded ambiguity or that the lower scaling survives arbitrary roughened/slit-damaged geometries. The ballistic ratio tends to infinity in this mathematically specified family, and holds uniformly on lambda≥lambda0>0 after allocating a constant depending on lambda0.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The replay verifies the phase recipe, an integer-row version of the ray clearance, and a rational cosine-density bound.
