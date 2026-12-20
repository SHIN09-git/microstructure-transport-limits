# An exact modulus–stress gauge in graded layer removal, and when two deformation traces remove it

Author self-check. A linear unit-width Euler–Bernoulli section with depth-dependent positive axial modulus E(z), z∈[0,1], and an initially flat, self-equilibrated axial residual stress σ(z). Each removal leaves [0,t], introduces no extra eigenstrain, and is released to zero resultant force and moment; boundaries, geometry and initial flat references are known. Not a real etch, plane-stress tensor recovery, or material test. [Layer-removal uncertainty experiments](https://doi.org/10.1016/j.ijmecsci.2006.07.002) infer through-depth stresses from curvature and selected elastic constitutive information; [graded elastic profiling](https://www.researchwithrowan.com/en/publications/through-thickness-elastic-profile-determination-of-functionally-g/) uses independent tensile/bending data. Our result concerns what two **free-release** deformation traces can or cannot jointly infer if the depth-dependent elastic modulus is itself unknown.

Write the free-release axial strain field a(t)+b(t) z (so b is signed curvature in this convention). Set

    A=∫_0^t E, B=∫_0^t z E, C=∫_0^t z² E,   S_i=∫_0^t z^i σ.
    S_0=−A a−B b, S_1=−B a−C b.

Since S_1′=tS_0′, differentiation gives (tA−B)a′+(tB−C)b′=0. Conversely that identity, together with finiteness and the vanishing initial integral at t=0, yields compatible S_i by taking σ=S_0′. If a(1)=b(1)=0 then both original force and moment vanish. A compatible flat reference can be realized by assigning the unchanged axial eigenstrain −σ/E.

## Exact both-trace alias, even when the original complete stiffness matrix is known

Take E_1=1. For t≤1/2 put b(t)=0, and for t≥1/2 take b(t)=(t−1/2)^2(1−t)^2. Then (tB−C)/(tA−B)=t/3; choose a(t)=∫_t^1 (v/3) b′(v)dv and define σ_1=S_0′ by the equations above. Over t≤1/2, a=a_0=−1/2880 is nonzero and constant. Let l=1/8,r=3/8, and ψ be the third z derivative of (z−l)^5(r−z)^5 on [l,r], zero outside. Integration by parts gives ∫ z^j ψ=0 for j=0,1,2, all boundary jets needed here vanish. Also |ψ|≤1000/4^7<1 by the product rule. Set

    E_2(z)=1+ψ(z),     σ_2(z)=σ_1(z)−a_0 ψ(z).

Both moduli are positive with matching endpoint modulus and matching all **three complete original section stiffness moments**. For remaining sections ending inside the inactive layer, the changes in residual stress and elastic relaxation cancel pointwise because a=a_0,b=0. After the whole perturbation support is included, additional effects ψ[(a−a_0)+bz] integrate to zero in both force and moment because the first three moments vanish. Thus the entire pair of traces a(t), b(t) is exactly shared, with different unknown E,σ. Both original residual stresses are self-equilibrated. This is not a global rescaling: all original A,B,C and both endpoint values agree precisely.

## Generic exact recovery with active curvature and one stiffness scale

Where b′≠0 define R=−a′/b′=(tB−C)/(tA−B). If that set is dense, the continuous modulus model uniquely extends R over every t>0. Let U=tA−B>0, V=tB−C=RU, so U′=A, V′=B=tU′−U. Then

    U′/U=(1+R′)/(t−R).

Because R is a weighted average of z∈[0,t] with positive weight (t−z)E, t−R>0. The equation determines U up to a constant on the whole connected depth interval; an absolute original A, or A at any one positive t, fixes the scale via U′. Obtain E=U″ and σ=−(A a+B b)′. This is exact identification under compatible smooth data; derivatives and regions near b′=0 make this an ill-conditioned procedure without extra calibration. The inactive open interval in the exact pair is precisely what this inference cannot bridge from free-release data alone. One curvature trace alone does not supply R at all.

Run `python3 check.py | cmp - replay.txt` for rational moment cancellation and nonzero gauge perturbation. The proof uses exact beam equilibrium rather than claiming the specimen in the named papers behaves by this one-dimensional model.
