# Can surface electrical measurements determine a contact layer's physical thickness?

**Research note, author self-check, not independently reviewed.** Exact results for a linear electroquasistatic, planar, single-layer model with a separately calibrated substrate. The observations are individual spatial Fourier-mode current responses to applied boundary potential modes. They are not point-probe readings, a collected device data set, a determination of the Onsager specimens' thickness, or a guarantee of measurement precision.

## Source and scope

[Onsager et al., section 2.4](https://doi.org/10.1002/aelm.202400848) infer about 1.0 ± 0.2 µm from a leaky-capacitor fit for several elastomer compositions, versus approximately 200–400 nm visually nanotube-free in SEM, and separately find strongly anisotropic bulk conduction. These probe related but different physical quantities; this note does not adjudicate their discrepancy. In a uniform one-dimensional series model, rearranging depth layers does not change the series integral. For flat transversely isotropic DC materials, [geoelectrical pseudodepth equivalence](https://academic.oup.com/gji/article/140/1/11/707806) is established prior art; compare [two-layer transfer recursions](https://pmc.ncbi.nlm.nih.gov/articles/PMC9932176/) and [spatial electrical contact admittance experiments](https://doi.org/10.1093/gji/ggs091). The general curved-interface inverse problem has a different framework; see [Alessandrini et al.](https://doi.org/10.3934/ipi.2018028). Here we give a finite-mode algebraic identifiability result, explain exactly when phase resolution increases the count, and give failure cases. We have not established publication priority.

## 1. Forward and two-wavenumber inversion

Let a slab occupy 0<z<h, with aligned tangential and normal electrical coefficients T=σ_t+iωε and N=σ_n+iωε, σ_t,σ_n,ε>0, all constant. The isotropic permittivity ε is unknown but shared by both directions and nondispersive over the excitations considered. In the semi-infinite substrate z>h the analogous coefficients are known. Let κ=√(TN), q=√(T/N), and β the known substrate analog of κ. Choose the passive roots: q has positive real part, κ=Nq is in the first quadrant for ω>0, while κ and β are positive at DC. The potential for mode exp(i k x), k>0, solves (N u')'=k² T u. In the slab it is a linear combination of exp(±kqz); in the substrate take the decaying mode. With unit surface voltage let Y(k) be the modal entering current. Continuity of potential and current at z=h gives
`
A=(β−κ)/(β+κ),      Z=exp(−2k d),      d=h q,
Y(k)/k = κ (1+A Z)/(1−A Z).
`
Indeed, if U,V are the decaying/growing wave components at the back of the slab, matching gives κ(U−V)=β(U+V), hence V/U=−A. Propagating back to z=0 yields the displayed expression. Passivity gives |A|<1, |Z|<1. The imaginary part of the modal entering admittance is also positive at positive ω by the energy identity, using Im T,Im N>0 in both regions; the real part is positive for the same reason.

For x=Y(k)/(kβ), y=Y(2k)/(2kβ), s=κ/β, denote f_s(v)=(v−s)/(v+s). Then f_s(x)=A Z, f_s(y)=A Z². If s≠1, elimination yields
`
s²=[2 x y−x²(y+1)]/(y+1−2x),  Z=f_s(x)/A .
`
To check, expand f_s(y)(1−s)/(1+s)=f_s(x)², clear denominators and divide out the nonzero factor 2s. There is exactly one square root with Re s>0 because κ and β lie in the same first quadrant. The denominator is nonzero for the model: were y+1=2x, the cleared equation forces x(x−1)²=0, but x≠0 by passivity, and x=1 would imply (1−s)(1−Z)=0 although s≠1 and |Z|<1. Thus equality x=1 diagnoses exact matching κ=β, with no d information at that excitation. Very small contrast must not be treated as exact matching in experimental data.

At DC, all modes depend only on κ=√(σ_t σ_n) and d=h√(σ_t/σ_n). In particular for any c>0, replacing (h,σ_t,σ_n) by (h/c,cσ_t,σ_n/c) leaves the full DC response unchanged. This is the already-known planar anisotropic ambiguity, not a new obstruction.

## 2. One visible AC excitation: two modes if the phase is identifiable, three otherwise

Take ω>0 with κ≠β. Two modes k,2k give κ and Z. Let a=−log|Z|/(2k)>0; the candidates for d are a+i b with b ranging over the phase branches −arg(Z)/(2k)+π integers/k. For a given branch d, define
`
h² = Im(κ d)/Im(κ/d),     T=κ d/h,     N=κ h/d.
`
These recover σ_t=Re T, σ_n=Re N and ε=Im T/ω. Keep exactly the candidates for which κd and κ/d both belong to the open first quadrant. Necessity follows from the physical coefficients. Sufficiency: the formula equalizes their imaginary parts after scaling, and makes T N=κ² and d/h=√(T/N) in the passive branch. Each such candidate produces exactly the given two mode readings.

There are finitely many branches: if θ=arg κ then passivity implies |arg d|<min(θ,π/2−θ)≤π/4, hence |b|<a. This bounds the number of branch integers using only the observed attenuation. For example, if a≤π/(2k), the two initial modes uniquely determine d. Otherwise choose a third mode k3=π/(4a); all admissible phases of exp(−2k3 d) are now in (−π/2,π/2). With known κ the third response gives that factor explicitly, so d is unique without relying on a small-phase assumption at the original k. Alternatively, an exactly known irrational k3/k also separates finite phase branches under exact readings; this is not a numerical robustness guarantee.

Two modes alone can genuinely be ambiguous. In normalized units fix k=ω=1, κ=1+i, and use d=6 versus d=6+iπ. Both κd and κ/d lie in the first quadrant in both cases, both give Z=e^(−12) at k=1, and both give the same Z² at 2k. Choose a known isotropic substrate β=2+i so the layer is visible. The reconstruction formulas give different physical h. For the first h=6; for the second h²=(6+π)(36+π²)/(6−π)>36. A longer third mode k3=π/24 separates them. This alias is exact, not caused by noise.

## 3. A phase-free alternative using DC and AC

Measure k,2k at DC and at one nonzero ω. For simplicity assume both reflections nonzero. Let P=κ_DC², C=κ_AC², and d0>0,d1>0 be the optical DC thickness and real part of the optical AC thickness from the respective log moduli. Then
`
ε=√(P−Re C)/ω,      σ_t+σ_n=Im C/(ω ε),      σ_t σ_n=P.
`
The ordering of the two roots is found without phase. If σ_t>σ_n, then |q_AC|<√(σ_t/σ_n), hence d1<d0. If σ_t<σ_n, then Re(q_AC²)=(σ_t σ_n+(ωε)²)/(σ_n²+(ωε)²)>σ_t/σ_n; the first-quadrant square root formula gives Re q_AC>√(σ_t/σ_n), so d1>d0. If the two roots coincide their assignment is immaterial. Recover h=d0/√(σ_t/σ_n).

If the substrate is also modeled by fixed positive σ values and scalar ε, isolated matching is tractable. When DC visible but AC flat, the AC value still gives κ_AC=β; the known DC P thus identifies ε and the unordered σ's. Any other positive excitation ω' is visible: the real parts of κ²−β² are affine in ω² and cannot vanish at two distinct positive frequencies if the DC value is nonzero. One additional spatial mode at ω' yields its d1 and resolves order by the same test. When DC flat but AC visible, use the general single-excitation method of §2. If both DC and one AC are exactly flat, then P, ε, and sum of conductivities agree with the substrate. This means κ=β at all frequencies, and no such modal data can infer thickness. With an anisotropic substrate, an orientation-swapped layer is a nontrivial example of this actual interface being invisible.

## 4. Boundaries on use

These are injectivity and explicit inverse results, not unconditional stability. Thin layers with different fixed contrasting coefficients have Y(k)/k→β as h→0; layers with h and h+1 have Y(k)/k→κ as h→∞. At any finite list of fixed modes these processes erase, respectively, coefficient and thickness differences. Near matching the signal also vanishes. A later physical benchmark needs mode-generation/calibration, sensitivity and noise margins under finite contact geometry, and tests of scalar nondispersive ε. Conductivity anisotropy, dielectric anisotropy, dispersive permittivity and multicontact geometries cannot be interchanged without new arguments. Taking ω so high that the electroquasistatic model fails is outside scope.

## Replay

From this directory run `awk '/^```python$/{p=1;next} /^```$/{if(p)exit} p' README.md | python3 -`. Standard library only. The numerical examples are illustrative checks, not the analytic certification of the identities. The AC-matching example verifies its integer algebra separately using exact rationals.

```python
from cmath import exp, sqrt
from math import log, pi, isclose
from random import Random
from fractions import Fraction as F

def parts(t,n,e,w):
    T,N=complex(t,w*e),complex(n,w*e)
    q=sqrt(T/N)
    return N*q,q
def adm(par,base,w,k):
    h,t,n,e=par
    K,q=parts(t,n,e,w)
    B,_=parts(*base,w)
    C=(B-K)/(B+K)
    z=exp(-2*k*h*q)
    return k*K*(1+C*z)/(1-C*z)
def inv2(X,Y,B,k):
    x,y=X/(k*B),Y/(2*k*B)
    if abs(x-1)<1e-12 and abs(y-1)<1e-12:
        return B,None
    s=sqrt((2*x*y-x*x*(y+1))/(y+1-2*x))
    assert s.real>0
    z=((x-s)/(x+s))/((1-s)/(1+s))
    return s*B,-log(abs(z))/(2*k)
def inv1(X,K,B,k):
    x,s=X/(k*B),K/B
    z=((x-s)/(x+s))/((1-s)/(1+s))
    return -log(abs(z))/(2*k)
def recover(par,base,k=0.3,w=1):
    K0,d0=inv2(adm(par,base,0,k),adm(par,base,0,2*k),parts(*base,0)[0],k)
    K1,d1=inv2(adm(par,base,w,k),adm(par,base,w,2*k),parts(*base,w)[0],k)
    P=K0.real**2; C=K1*K1
    e=sqrt(P-C.real).real/w
    S=C.imag/(w*e)
    t=(S+sqrt(S*S-4*P).real)/2
    n=P/t
    assert d0 is not None and d1 is not None
    if d1>d0: t,n=n,t
    return d0/sqrt(t/n).real,t,n,e

base=(12,12,6)
for t,n in [(17,4),(4,17)]:
    got=recover((1,t,n,6),base)
    assert all(isclose(a,b,rel_tol=1e-11) for a,b in zip(got,(1,t,n,6)))
print('both anisotropy orientations recovered, h=1, eps=6')

rng=Random(32017)
for i in range(40):
    h=rng.uniform(.4,1.3); t=rng.uniform(1,4);n=rng.uniform(7,10)
    if i%2: t,n=n,t
    e=rng.uniform(2,7)
    got=recover((h,t,n,e),base)
    assert all(isclose(a,b,rel_tol=2e-8) for a,b in zip(got,(h,t,n,e)))
print('40 seeded, nondegenerate model reconstructions passed')

# DC-matched but AC phase aliases at k and 2k; irrational k ratio separates.
dc_matched=(sqrt(68).real,sqrt(68).real,6)
A=(pi,17,4,6)
B=(2.5*pi,4,17,6)
for w in [0,1]:
    for k in [1,2]:
        assert abs(adm(A,dc_matched,w,k)-adm(B,dc_matched,w,k))<1e-12
assert abs(adm(A,dc_matched,1,sqrt(2).real)-adm(B,dc_matched,1,sqrt(2).real))>1e-6
print('DC-matched alias at k,2k; irrational spatial mode resolves')

# AC matching at w=1: (film P,S,eps)=(7,14,1), (base P,S,eps)=(10,7,2).
base2=(5,2,2)
P=(.7,7+sqrt(42).real,7-sqrt(42).real,1)
assert F(7)-1==F(10)-4 and F(14)*1==F(7)*2
assert abs(adm(P,base2,1,.3)/.3-parts(*base2,1)[0])<1e-11
assert abs(adm(P,base2,2,.3)/.3-parts(*base2,2)[0])>1e-3
K=parts(P[1],P[2],P[3],2)[0]
d=inv1(adm(P,base2,2,.3),K,parts(*base2,2)[0],.3)
assert isclose(d,P[0]*parts(P[1],P[2],P[3],2)[1].real,rel_tol=1e-11)
print('one-frequency AC match handled by one extra spatial mode at another excitation')

for h in [.2,1,5]:
    for w in [0,1,2]:
        assert abs(adm((h,2,5,2),base2,w,.8)/.8-parts(*base2,w)[0])<1e-11
print('orientation-swapped matched interface is invisible at every checked mode')

def from_depth(K,d,w):
    hd=sqrt((K*d).imag/(K/d).imag).real
    T,N=K*d/hd,K*hd/d
    assert min(T.real,N.real,T.imag,N.imag)>0
    assert isclose(T.imag,N.imag,rel_tol=1e-13)
    return hd,T.real,N.real,T.imag/w

B0=(2,2,1)
p0=from_depth(1+1j,6+0j,1)
p1=from_depth(1+1j,6+1j*pi,1)
assert all(isclose(a,b) for a,b in zip(p0,(6,1,1,1)))
assert not isclose(p0[0],p1[0])
for k in [1,2]:
    assert abs(adm(p0,B0,1,k)-adm(p1,B0,1,k))<1e-13
k3=pi/24
assert abs(adm(p0,B0,1,k3)-adm(p1,B0,1,k3))>1e-4
print('single-AC two-mode phase ambiguity exhibited; adaptive longer mode resolves')
```
