# Confined normal-force measurements break the joint hydraulic Biot gauge

Author self-check. This combines the [joint half-space normal/pressure/flow gauge](../poroelastic-joint-hydraulic-mechanical-gauge/README.md) with a separate, known-thickness **laterally confined** one-dimensional slab made from the same homogeneous linear material, elastic frame, zero prehistory. Confined consolidation is classical (e.g. [compressible-phase isotropic consolidation](https://www.sciencedirect.com/science/article/abs/pii/S0266352X19304355)); this note provides an explicit minimal-readout result within a specified combined protocol, not a new consolidation equation or an instrument. Normal force and prescribed or measured axial displacement are calibrated; friction, side leakage and finite confinement accuracy are not evaluated.

**Result.** Suppose half-space measurements have fixed Z_d,Z_u,S,κ, with B=Z_u−Z_d>0, J=√(BS/2)>0 and τ=S/κ. An otherwise indistinguishable one-parameter family is indexed by u=G/M=J/α, 0<u<3/4, with c>0. Two confined axial compliance values at any distinct positive real Laplace evaluations uniquely determine u, hence α,G,K,c,κ, even for auxetic materials. One such value is enough if the drained Poisson ratio is known nonnegative. Conversely an exact one-rate confined measurement can still fail for allowed auxetic media, even after the entire joint half-space operator was measured.

## Slab solution

Let z∈[0,d] be the depth of the slab, with axial motion w(z), no lateral strain, bottom supported, top hydraulically drained p(0)=0 and bottom sealed p′(d)=0. Axial stress T=M w′−αp is spatially constant. At a real positive s,

    κ p″−sS p=sα T/M,
    p(z)=−(αT/(MS)) [1−cosh(m(d−z))/cosh(md)],  m=√(sτ).

Integrate w′=(T+αp)/M from the supported base. The surface compliance D(s)=w(0)/(−T) is

    D(s)/d=[β+(1−β) H(s)]/M,    β=c/S,
    H(s)=tanh(d√(sτ))/(d√(sτ)).

At s=0 this recovers the one-dimensional drained compliance; at high s it approaches β/M. The familiar function H decreases strictly from 1 to 0 because tanh x=∫_0^x sech² y dy, and H(x) is the average of a strictly decreasing integrand.

Within the joint half-space family M=Z_d/[2u(1−u)] and α=J/u. Substitute β=1−α²/(MS) to get an especially simple expression:

    V(s):=Z_d D(s)/(2d)=u(1−u)−b(s)(1−u)^2,
    b(s)=(B/Z_d)[1−H(s)].

For s_2>s_1, b(s_2)>b(s_1), so

    1−u = √[(V(s_1)−V(s_2))/(b(s_2)−b(s_1))].

We take the positive branch because u<3/4. Then α=J/u, G=Z_d/[2(1−u)], M=G/u, K=M−4G/3 and c=S−α²/M. This is a closed-form inverse. Its conditioning deteriorates when the b difference is small (e.g. both observations in the same asymptotic regime); no absolute noise floor is assumed.

For one observation at b, the derivative of V with respect to u is 1−2u+2b(1−u)>0 on u≤1/2 for finite s>0. Nonnegative drained Poisson ratio gives exactly u≤1/2. On the larger admissible class the same quadratic can have two preimages around its vertex (1+2b)/(2+2b). For the two explicit materials B,C in the joint-gauge note, u=1/2 and 2/3 and B/Z_d=1/4. At the unique finite s where H(s)=1/5, b=1/5; both give V=1/5. Both complete half-space maps plus that one confined reading are therefore exactly equal, not just close. The value of s is defined by continuity and strict monotonicity rather than a rounded approximation.

If only Z_d,Z_u,τ are already known, the same two confined values fix u and the additional grouped mechanical quantities, but do not fix S or κ separately: simultaneous (α,S,κ,c)→(aα,a²S,a²κ,a²c) preserves both this confined relation and the binary-drainage normal half-space response. This is why the starting premise explicitly includes S and κ. Run `python3 check.py | cmp - replay.txt` for the exact crossing algebra; no actual apparatus was run.
