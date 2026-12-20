#!/usr/bin/env python3
from math import sqrt,tanh
D=1.7;k0=2.;amp=.8;z=1.3
# k=k0+amp*cos(x), with q supported at ±1, Galerkin tridiagonal.
def solve_diag(N,m,z,H):
    ids=list(range(-N,N+1))
    def symbol(j):
        a=sqrt(z*z+D*m*m*j*j)
        return sqrt(D)*a*(tanh(H*a/sqrt(D)) if H is not None else 1.)
    d=[symbol(j)+k0 for j in ids];b=[amp/2 if abs(j)==1 else 0. for j in ids];q=b.copy()
    h=amp/2
    for j in range(1,len(d)):
        r=h/d[j-1];d[j]-=r*h;b[j]-=r*b[j-1]
    for j in range(len(d)-1,-1,-1):
        b[j]=(b[j]-(h*b[j+1] if j<len(d)-1 else 0))/d[j]
    t0=symbol(0);g=t0/(t0+k0);dZ=g*g*sum(a*b for a,b in zip(q,b))
    Lo=g*g*(amp**2/2)/(symbol(1)+k0+amp)
    Hi=g*g*(amp**2/2)/(symbol(1)+k0-amp)
    assert 0<Lo<=dZ<=Hi
    return dZ,g*g*amp**2/(2*D)
for H in (None,1.4):
    last=1.
    for m in (1,4,16,64,256):
        e,A=solve_diag(40,m,z,H)
        assert e<last;last=e
    assert abs(256*e/A-1)<.01
    print(f'H={H}: m*deficit at m=256 {256*e:.8f}, limiting value {A:.8f}')
for m,z in ((300,400),(3000,4000)):
    e,_=solve_diag(40,m,z,1.4)
    correct=amp**2/(2*sqrt(D)*sqrt(1+D*(m/z)**2))
    assert abs(z*e/correct-1)<.012
print('same histogram rescaling: positive-real flux convergence and joint limit PASS')
