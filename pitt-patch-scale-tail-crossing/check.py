#!/usr/bin/env python3
from math import sqrt,tan,tanh,pi
D=1.7;H=1.4;k=2.;amp=.8
def g(l):
    return sqrt(D*l)*tan(H*sqrt(l/D))
def bis(fun,lo,hi):
    assert fun(lo)<=0<=fun(hi)
    for j in range(62):
        q=(lo+hi)/2
        if fun(q)>0:hi=q
        else:lo=q
    return (lo+hi)/2
lstar=bis(lambda l:g(l)-k,0,D*pi*pi/(4*H*H)*.9999)
theta=H*sqrt(lstar/D)
gp=sqrt(D)/(2*sqrt(lstar))*tan(theta)+(H/2)*(1+tan(theta)**2)
C=amp**2/(2*D*gp)
# Positive and negative Fourier half-rails decouple on removing zero.
def J(m,l,N=36):
    sym=lambda n:sqrt(D)*sqrt(D*m*m*n*n-l)*tanh(H*sqrt(D*m*m*n*n-l)/sqrt(D))
    d=sym(N)+k
    for n in range(N-1,0,-1): d=sym(n)+k-(amp/2)**2/d
    return 2*(amp/2)**2/d
last=0.
for m in (2,4,16,64,256):
    eig=bis(lambda l:g(l)-k+J(m,l),0,lstar)
    assert last<eig<lstar
    last=eig
    print(f'm={m:3}: tail eigenvalue {eig:.9f}, scaled gap {m*(lstar-eig):.8f}')
assert abs(256*(lstar-last)/C-1)<.01
print(f'homogeneous {lstar:.9f}; limiting constant {C:.8f}: PASS')
