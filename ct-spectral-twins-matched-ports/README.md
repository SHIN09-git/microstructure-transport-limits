# Exact spectrum twins with identical inlet and outlet masks, but different bulk and kinetic diffusion

Author-side mathematical stage. There is a strengthened 500³ pair for the [67%-solid logarithmic-spectrum holdout](../ct-log-spectrum-diffusion-holdout/README.md): the actual pore masks on both reservoir faces agree **pointwise**, including the first two and last two voxel planes. Both pore phases remain wholly connected and through-spanning. The exact raw and 2×2×2-binned log-power feature still agrees. Nonetheless the bulk inverse-tortuosity ratio exceeds 21, and the same finite-specimen linear flight model has kinetic transmission ratio >2.2 **for every mean free path**, including the collisionless limit. Inlet aperture area or imaging either port slab cannot distinguish this pair. The narrow internal cross-sectional areas differ; this does not claim a matched internal minimum cut, realistic spherical catalyst morphology, or a real transition-regime experiment.

## Construction, exact pore and face counts, and Fourier equality

On x,z∈{0,…,249} let P be the row prefix with row widths
```
125 at z=0,249;
176 at z=38,…,211;
152 at z=37,212;
1 otherwise.
```
Widths sum to 31,250, exactly half of this grid, and are symmetric in z. Set A=1−P and B=the x reflection of P. Multiply open masks by y<165 and duplicate all three directions by two, making the 500³ pair. At either reservoir face both patterns are open exactly on x≥250, y<330. Copying each coarse voxel to a 2×2×2 block implies the two port layers agree through their full 2-voxel thickness. Both masks have 33% pore volume, share the always-open x=249 coarse column, and all their rows are terminal prefixes: every pore voxel reaches both faces. A contains the full axial straight region with coarse x≥176 and y<165. B has 36 consecutive narrow coarse rows just after each 1-row port chamber.

The exact cyclic spectrum of P matches its half-volume complement. Further, the z reversal symmetry makes powers invariant under k_z sign reversal (z reversal includes a harmless phase factor). Real data give simultaneous sign symmetry, so powers are also invariant under k_x sign reversal. Therefore x reflection does not change the spectrum of P and A, giving equality of the two candidates' powers. Product in y, replication and aligned binning preserve these identities; solid versus pore encoding also preserves equality at DC and every other mode as in the baseline. No floating-point tie is assumed. 

## Bulk graph certificate

The interior narrow rows are still 72 voxel planes at either end of B (just beyond the broad entrance/exit plateaux). Use a trial concentration whose whole drop lies over the 142 internal narrow-to-narrow axial edges; every active edge layer has only 2×330 axial pore edges. A retains the 148×330 disjoint full straight columns, providing the same lower graph conductance. Thus the exact ratio lower bound remains 10508/499. Both effective porosities equal 0.33, so this applies also to the paper's reciprocal-tortuosity target.

## Kinetic certificate: replacing a chamber by an upper-bound reservoir

The interior prism of A is unchanged, so its [ballistic and many-collision lower bounds](../ct-kinetic-all-mean-paths/README.md) apply directly. To upper-bound B, set the trial potential identically 0 throughout its front 2-voxel broad port chamber. On the remaining narrow sleeve of physical length 72/500 it rises linearly to 1; thereafter it stays 1, including the upper port chamber. The sleeve is entered through a narrow planar aperture at depth 2/500. For this particular trial the energy is exactly the truncated-domain trial energy with the aperture treated as an artificial 0 electrode. This is a trial argument, not a claim the actual chamber causes no resistance.

To see the truncation identity, terms with both event locations above the cut are unchanged, and terms with both below it vanish. A straight flight crossing the cut crosses it only once. Parameterize such upward segments by their point and inward direction at the cut. Follow that same direction backward into the lower chamber to its first physical surface, at distance R; grazing exceptional directions may be ignored. Cosine surface measure transports across a free ray as normal-direction flux, and along its backward segment the contribution from the last event is the sum of the bulk density exp(−r/lambda) dr/lambda for r∈(0,R) and surface survival exp(−R/lambda). This sums exactly to 1, including an absorbing reservoir contribution if the backward ray meets it first. In the collisionless case it is the single surface term. Concretely the reversible joint kernels above and the volume Jacobian dV=(normal cosine at cut)·darea·dr give precisely these factors. Hence cross-cut links aggregate to the same Lambertian incoming aperture kernel as a normalization-one reservoir, after subsequent upper-flight survival; reversibility accounts for downward edges in the half-energy. This reasoning uses last events, not a multiple-collision path pretending to be one straight segment.

The aperture and sleeve geometry have the same w,b,ell as in the earlier upper proof, so all its per-event energy estimates and exact mean-free-path interval cover transfer unchanged. A’s early direct-prism lower and its extended bulk flux lower use the original thickness one and likewise do not change. The resulting uniform ratio is strictly above 2.2.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The checker verifies the new shape, both identical port masks, both narrow-edge counts and exact Fourier symmetries on a toy grid by integer cyclic correlation; the linked exact checker supplies the unchanged kinetic constants. No trained estimator or specimen download is needed.
