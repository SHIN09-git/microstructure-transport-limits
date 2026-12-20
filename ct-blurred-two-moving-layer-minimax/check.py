from math import sin,cos,pi
from cmath import exp,log
from fractions import Fraction as F
from random import Random

rng=Random(8124)
def data(l,u):
    t=u-l;c=(u+l)/2
    return t, exp(-2j*pi*c)*sin(pi*t)/pi
for i in range(500):
    l=rng.uniform(-2,2);t=rng.uniform(.1,.9);u=l+t
    dL=1e-6*rng.uniform(-1,1);dU=1e-6*rng.uniform(-1,1)
    p,z=data(l,u);q,w=data(l+dL,u+dU)
    d=q-p;c=-log(w/z).imag/(2*pi)
    l1=c-d/2;u1=c+d/2
    assert abs(l1-dL)<1e-14 and abs(u1-dU)<1e-14
    clin=-((w-z)/z).imag/(2*pi)
    assert abs(c-clin)<1e-10
print('two-mode lift inversion',500)

a,b=F(5,4),F(7,20)
for m in range(1,40):
    d=F(m,40);eps=F(1,10**8)
    arv=lambda n:n*a+(1-n)*b
    har=lambda n:1/(n/a+(1-n)/b)
    assert (arv(d+eps)-arv(d))/eps==a-b
    # Both primal and normal traction signs are positive when phase a expands.
    assert (har(d+eps)-har(d))/eps==har(d+eps)*har(d)*(1/b-1/a)
print('signed tangent and normal flat-interface checks',39)

# A pair of volumes spanning circular coordinates: translating both faces
# changes F_1, even when their thickness and F_0 are exactly unchanged.
p,x=data(-.1,.55);q,y=data(.1,.75)
assert abs(p-q)<1e-15 and abs(x-y)>.25
print('fixed thickness does not fix the first vertical moment')
print('PASS')
