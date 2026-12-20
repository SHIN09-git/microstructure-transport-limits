from fractions import Fraction as F
from math import pi
a=F(1,200); odd={1:a,3:-3*a,5:a}; other={1:-a,3:3*a,5:a}
assert sum(v/n for n,v in odd.items())==sum(v/n for n,v in other.items())
assert all(odd[n]**2==other[n]**2 for n in odd)
assert any(odd[n]!=other[n] for n in odd)
assert any(odd[n]!=-other[n] for n in odd)
assert F(1,2) > 15*a*F(22,7)
def Z(q,A,pure):
    # All Fourier coefficients here are amplitudes of the unnormalized sine.
    # Ctheta= integral theta(1-theta): even cross terms fixed; odd modes orthogonal.
    Ctheta=11/48-sum(float(v*v)/2 for v in A.values())
    z=0 if pure else 1/q
    for n in range(1,2049):
        d=float(A.get(n,0)) if n%2 else -1/(n*pi)
        if pure:d+=2/(n*pi)
        lam=(n*pi)**2
        z+=lam/(lam+q)*d*d/2
    return z+Ctheta
for q in (.1,1,10,100):
    a0,b0=Z(q,odd,False),Z(q,other,False)
    a1,b1=Z(q,odd,True),Z(q,other,True)
    assert abs(a0-b0)<1e-12 and abs(a1-b1)>1e-5
    print('q=',q,'common cross-rail',f'{a0:.7f}','electronic-only difference',f'{a1-b1:.7f}')
