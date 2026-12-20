from fractions import Fraction as F
from decimal import Decimal as D,getcontext
getcontext().prec=60
rates=[1,3]; v=[F(1,2),F(1,2)]
rho=[2*v[i]*sum(F(mu,l+mu)*vj for mu,vj in zip(rates,v)) for i,l in enumerate(rates)]
assert rho==[F(5,8),F(3,8)]
for w in (1,2,10):
    Kreal=sum(vj*F(l*l,l*l+w*w) for l,vj in zip(rates,v))
    Kimag=-sum(vj*F(l*w,l*l+w*w) for l,vj in zip(rates,v))
    rhs=sum(rh*F(l*l,l*l+w*w) for l,rh in zip(rates,rho))
    assert Kreal**2+Kimag**2==rhs
    if w==1: assert rhs==F(13,20)
print('two-atom reweighting 5/8,3/8 gives harmonic square 13/20 at normalized omega=1')
m=[D(l)*D(r.numerator)/D(r.denominator)/2 for l,r in zip(rates,rho)]
def T(x):
    return [-sum(mj*vj.exp()/D(l+mu) for mu,mj,vj in zip(rates,m,x)).ln() for l in rates]
x=[D(0),D(0)]
for _ in range(200):
    z=T(x); x=[zi-z[0] for zi in z]
t=T(x)[0]/2
recovered=[(xi+t).exp()*mi/D(l) for xi,mi,l in zip(x,m,rates)]
assert max(abs(r-D('.5')) for r in recovered)<D('1e-48')
print('inverse positive scaling recovers both original masses to < 1e-48 (Decimal illustration)')
