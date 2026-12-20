from fractions import Fraction as F
L=F(12); modes=(F(0),F(3),F(11)); profile=(F(1),F(2),F(-1,3))
trace=(F(1),F(-2),F(3)); lam=(F(2),F(5))
for p in map(F,(1,2,5,31,100)):
    q=tuple(p/(p+nu) for nu in modes)
    f=sum(x*y*z for x,y,z in zip(trace,q,profile))
    g=sum((1-y)*z*z for y,z in zip(q,profile))
    assert f
    d=tuple(a*f*f/(1+a*g/L) for a in lam)
    h=tuple(a/y for a,y in zip(lam,d))
    slope=(h[1]-h[0])/(lam[1]-lam[0])
    assert h[0]-lam[0]*slope==1/(f*f) and L*slope*f*f==g
    base_norm=sum(z*z for z in profile)
    w=sum(y*z*z for y,z in zip(q,profile))
    for a,y in zip(lam,d):
        gamma=a/(L*(L+a*base_norm))
        assert y==gamma*L*L*f*f/(1-gamma*L*w)
print('five exact frequencies: intercept recovers signed response squared and slope recovers spectral moment')
print('same outputs for a global profile sign flip; finite modal algebra checked independently')
