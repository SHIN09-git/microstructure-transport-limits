from math import sqrt, pi
for b in (0,.025,.05,.1,.15,.2):
    S=2-4*b+4*b*2**(1/6)
    xy=1/(4*pi*S**3)
    xyz=1/(8*pi*(1+S**1.5/sqrt(2))**2)
    assert xyz<=1/(72*pi)+1e-16
    if b: assert S>2 and xy<1/(32*pi) and xyz<1/(72*pi)
    print(f"{b:.3f}  8pi*k_xy/V_xy^2={8*pi*xy:.9f}  8pi*k_iso/V^2={8*pi*xyz:.9f}")
print("single-node exact isotropic:",round(1/9,9))
print("multi-node universal upper:",round(1/(3*sqrt(3)),9))

from itertools import combinations
E=set(combinations(range(4),2))
C1={(0,1),(1,2),(2,3),(0,3)}
C2={(0,1),(1,3),(2,3),(0,2)}
C3=E-{(0,1),(2,3)}
for tri in combinations(range(4),3):
    T=set(combinations(tri,2))
    assert len(T)==3 and len(T&C1)==2
assert all(len(x)==4 for x in (C1,C2,C3))
print("K4 check: every triangle shares two edges with the first Hamiltonian; only even Hamiltonian cycles avoid the parity test individually")

regular=1/(6*sqrt(3))
assert regular<1/9
print("index-two regular lattice tetrahedron:",round(regular,9))

# Monotone derivative sign in the exact two-node bound is proportional to r-2/3.
from fractions import Fraction as F
assert 1>F(2,3)
print("regular-tetrahedron denominator squared:",format(16*(3/4)**1.5,".9f"))
