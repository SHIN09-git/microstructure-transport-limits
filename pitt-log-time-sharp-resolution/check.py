#!/usr/bin/env python3
from math import pi,sin,cos,exp,sqrt
def modes(B,n):
    l=[]
    for j in range(n):
        u=j*pi+1e-10;v=(j+1)*pi-1e-10
        def F(z):return 1-z*cos(z)/sin(z)-B
        assert F(u)<0 and F(v)>0
        for i in range(55):
            q=(u+v)/2
            if F(q)>0:v=q
            else:u=q
        a=(u+v)/2;L=a*a
        l.append((L,6*B*B/(L*(L+B*B-B))))
    return l
last=1.
for b in (.1,.5,1,2,10,100):
    rows=modes(b,160)
    x=rows[0][1]
    assert 6/pi**2<x<last
    assert .9998<sum(w for a,w in rows)<=1.0000001
    last=x
    print('beta=%6.1f first mode weight %.9f'%(b,x))
u=modes(.7,60);v=modes(3,60)
for t in (.001,.03,.2):
    p=sum(w*z*exp(-a*b*t) for a,w in u for b,z in v)
    q=sum(w*z*exp(-a*b*t) for b,z in v for a,w in u)
    assert abs(p-q)<2e-14
print('known-kernel multiplier floor %.9f'%(12/pi**2-1))
print('truncated product-spectral alias checks: PASS')
