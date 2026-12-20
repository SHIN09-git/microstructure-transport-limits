# Passive finite-spectrum indentation aliases with all four plateaux matched

Author self-check; theoretical homogeneous isotropic **quasistatic** linear-viscoelastic half-space, not a material fit, contact experiment or priority claim. The normal indentation modulus and added circumferential strain readout are already derived by [the experimental-mechanics measurement paper](https://doi.org/10.1007/s11340-017-0342-7), equations (14)–(15), and the fixed-radius viscoelastic correspondence is classical ([flat-punch analysis](https://doi.org/10.1002/%28SICI%291099-0488%2820000101%2938%3A1%3C10%3A%3AAID-POLB2%3E3.0.CO%3B2-6)). Here the specific inverse question is whether independent knowledge of bulk and shear low/high plateaux, passivity, and *the entire normal transfer* is enough to recover the dynamic spectra. It is not; the counterexample uses only strictly positive finite Prony models.

## Normal-only boundary data and exactly matched passive materials

Write G(s),K(s) for shear and bulk operational moduli (Laplace variable times the corresponding relaxation functions), and put H=K+G/3. Classical normal surface compliance under prescribed normal traction is proportional to 1/M(s), with

    M = 4 G(3K+G)/(3K+4G) = 4 G H/(G+H).
    4/M = 1/G+1/H.

In particular this controls all fixed-area frictionless normal half-space transfer measurements. Geometry-dependent thin films, inertia, surface shear readout, or calibrated mixed material boundary conditions can be different experiments; the result is not about those.

A common reference combined compliance is N=(s+3/2)(s+6)/[(s+1)(s+4)]. Decompose it into two alternative sum pairs 1/G_i and 1/H_i:

    G1=(5/4)(s+1)/(s+3/2)
    H1=5(s+1)(s+4)/[(s+3/2)(s+14)]
    G2=(5/4)(s+4)/(s+6)
    H2=5(s+1)(s+4)/[(s+6)(s+7/2)].

The sums 1/G_i+1/H_i both equal N exactly, so M_i=4/N as a rational function. For both materials G(0)=5/6, G(∞)=5/4, K(0)=85/126, K(∞)=55/12. Both Poisson ratio endpoints are also matched, ν(0)=1/16 and ν(∞)=3/8 in the operational convention. Each material is strictly passive in the generalized Maxwell sense: all baseline moduli and mode increments in G and K are strictly positive. G1 and G2 each have one increment 5/12 at different rates 3/2 and 6. K1 has mode increments 7/36 at 3/2 and 26/7 at 14; K2 has 5/7 at 7/2 and 115/36 at 6. Thus matching plateaux does not just leave a constant Poisson-ratio offset, and the ambiguity is not an artifact of permitting nonpassive spectra. At s=1 the shear values are 1 and 25/28, yet both normal operational moduli equal 16/7.

## A positive open parameter family, even near incompressible endpoints

Let 1<r<t, 0<a<1 and replace N by (s+r)(s+r t)/[(s+1)(s+t)]. Give shear compliances a(s+r)/(s+1) and a(s+r t)/(s+t), and set each complementary H compliance to N minus that shear compliance. A sufficient open parameter condition is

    r(t−1)/[4(t−r)] < a < (t−r)/(t−1).

The H compliances have positive residues and interlaced real zeros (their second zero rates are t(r−a)/(1−a) and (r−a)/(1−a), respectively). Thus their reciprocals H have positive Maxwell increments. To check K=H−G/3, all unshared H poles give strictly positive increments, so only shared G/H pole matters. At its common compliance zero, derivative magnitudes satisfy |N'|=|A'|+|B'| for A=1/G, B=1/H; the H increment exceeds one-third of the G increment exactly when |N'|<4|A'|. At z=r this gives the stated lower condition and at z=r t the weaker condition a>r(t−1)/[4(r t−1)]. Endpoint bulk positivity follows from a>r/4; shear is positive directly. Hence all generalized Maxwell rates have the required positivity. For t=4, r=1+η slightly above one, a=1−η/2 obeys these strict inequalities and both matched Poisson ratio endpoints tend to 1/2 from below. This is an exact ambiguity but no guarantee of a fixed large contrast between the shear curves in that limit.

## Direct remedy and scope

An independent calibrated in-plane displacement/strain measurement under known normal traction accesses 1/(3K+G), hence 1/H, rather than 1/M alone. This is the distinction explicitly exploited in the cited indentation paper. Once H is known, 1/G=4/M−1/H and K=H−G/3, avoiding the degeneracy at the level of exact transfer functions. This addendum is not a claim that practical lateral readout is always well conditioned, especially for nearly incompressible material, or that a spherical depth-only history has the same model under moving frictional contact. No real material parameters were identified here.

Run `python3 check.py | cmp - replay.txt`. Exact rational checks compare Prony spectra, normal transfer and all four plateau constraints.
