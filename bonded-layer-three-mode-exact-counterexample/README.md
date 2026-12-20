# Exact three-mode aliases at moderate thickness in a bonded layer

Author self-check; same homogeneous isotropic rigid-bonded, shear-free quasistatic layer and classical kernel as [the finite-readout results](../bonded-layer-three-modes-unknown-thickness/README.md). This is an **existence proof of exact matching normal modal data** at k,2k,3k, not numerically close outputs, full spatial-spectrum equality, or an experiment. It shows the previous sufficiently large-thickness hypothesis cannot simply be discarded for this particular three-mode design. Both materials are allowed positive-bulk/shear **auxetic** solids; no claim of aliases under nonnegative Poisson ratio, or for a different modal design.

Use θ=3−4ν, l=2kd and W=(1−ν)/G. In the earlier notation amplitude Y_j=W(1−e(jl,θ)) and two scale-free coordinates are

    R=(Y_3−Y_2)/(Y_2−Y_1),    A=(Y_2−Y_1)/Y_3.

Choose R*=7/10000. On the closed rectangle θ∈[6,27/4], l∈[33/4,17/2] the attached directed interval checker proves:

1. ∂_l log R<0 throughout.
2. R(θ,33/4)>R* and R(θ,17/2)<R* throughout both θ edges (i.e. both horizontal segments at fixed l).
3. At θ=6 throughout the whole l interval, D_A<0; at θ=27/4 throughout the l interval, D_A>0, where

       D_A=∂_θ log A−(∂_l log A)(∂_θ log R)/(∂_l log R).

Thus a unique differentiable level curve l=l(θ) at R* joins the two sides. The function log A along it has negative endpoint derivative on the left and positive endpoint derivative on the right; its minimum is strictly below both endpoints. Any intermediate A between that minimum and the smaller endpoint value has a preimage on each side of a minimizer. This supplies two distinct θ and the same R,A. Choose W separately such that Y_3=1 for both. Because Y_2=1−RA and Y_1=1−(R+1)A, the calibrated triples then coincide exactly. Recover G=(1−ν)/W and K=2G(1+ν)/(3(1−2ν)); positivity follows from −1<ν<1/2 in the specified rectangle. One may take the laws as purely elastic constants (hence passive linear viscoelastic members); exact modal transfer then coincides for all times at these three k, not merely an approximate finite-frequency equality. No need to assume the thickness values differ: the matched triples already have distinct θ.

## Certificate method

Set x=exp(−L), P=(L+1)^2+θ², Q=L²+θ²+1, a=2θx/P and b=Qx/θ+x². The exact defect and logarithmic partials are

    e=(P/θ) x (1+a)/(1+b),
    ∂_θ log e=−1/θ+2θ/P + x(2/P−4θ²/P²)/(1+a) − x[1−(L²+1)/θ²]/(1+b),
    ∂_L log e=−1+2(L+1)/P − a[1+2(L+1)/P]/(1+a)
              − [x(2L−Q)/θ−2x²]/(1+b).

The checker combines three such intervals by rational arithmetic operations in directed Decimal contexts and outward-enclosed exp. Corrections use e(2l)/e(l) and e(3l)/e(2l), not subtraction of nearly equal amplitudes. It verifies complete rational-domain coverage by splitting any uncertified rectangle into two exact dyadic subrectangles until a strict sign is enclosed (with a finite depth limit that fails loudly). Run `python3 check.py | cmp - replay.txt`. The real roots are defined by the verified sign/continuity argument; the script does not round roots and then assert equality.
