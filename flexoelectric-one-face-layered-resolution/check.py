from fractions import Fraction as F
from math import comb
def c0(p):
    return sum(v*F(comb(j,j//2),2**j) for j,v in enumerate(p) if j%2==0)
b=F(3);a=F(2)
for d in range(1,11):
    p=[F(comb(2*d,j))*b**(2*d-j)*(-1)**j for j in range(2*d+1)]
    mass=c0(p)
    assert mass>0
    f=[v/mass for v in p]
    assert c0(f)==1
    t=[-v for v in f];t[0]+=1
    assert c0(t)==0
    assert sum(v*a**j for j,v in enumerate(f))==(b-a)**(2*d)/mass
print('exact one-face Chebyshev constant-mode compensation: PASS')
