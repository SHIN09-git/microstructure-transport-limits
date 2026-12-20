from fractions import Fraction as Q
from math import tanh, sqrt, exp
def Yin(y,t,x):
    return y*(x+y*tanh(t))/(y+x*tanh(t))
for s in (1.,3.,20.):
    for r in (0.,.2):
        y=2*sqrt(s+2)
        z=3*sqrt(s+1)
        w=1/(r+1/z)
        t=sqrt(s+2)*.4
        yr=Yin(y,t,w)
        assert abs((y-yr)/(y+yr)-exp(-2*t)*(y-w)/(y+w))<1e-14
        assert abs((1/w-1/z)-r)<1e-14
for speeds in ((Q(1),Q(1)),(Q(2,3),Q(4,3))):
    beta=(Q(3),Q(5))
    a=[b*speed for b,speed in zip(beta,speeds)]
    C=[b/speed for b,speed in zip(beta,speeds)]
    assert sum(speeds)==2
    assert [ai*ci for ai,ci in zip(a,C)]==[b*b for b in beta]
    assert sum(c*v for c,v in zip(C,speeds))==8
    z=speeds[0]
    P=z+z*z/2 # deposition profile 1+z, first interface primitive
    assert 2*P+1==(1+z)**2
print('conormal reflection, contact separation and exact depth-gauge example: PASS')
