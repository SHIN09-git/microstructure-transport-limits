#!/usr/bin/env python3
from math import sqrt, exp, tanh
def box(z,D,k,K,w):
    mid=sqrt(K*K+4*z*z/D)
    q1=(mid-K)/2;q2=(mid+K)/2
    a=exp(-q1*w);b=exp(-q2*w)
    lower=k*(1-b)/(D*q2+k*(1-b))
    upper=min(1,(k+2*D*q1*a)/(D*q1+k))
    return lower,upper
D=2.3;k=.7
for H in (.9,2.1):
    for z in (.5,1,4,16,80):
        slab=k/(k+sqrt(D)*z*tanh(z*H/(2*sqrt(D))))
        lo,hi=box(z,D,k,0,H/3)
        assert lo<=slab+1e-13 and slab<=hi+1e-13
for R in (.9,2.1):
    K=4/R;w=R/2
    for z in (.5,1,4,16,80):
        q=z/sqrt(D)
        sphere=k/(k+D*(q/tanh(q*R)-1/R))
        lo,hi=box(z,D,k,K,w)
        assert lo<=sphere+1e-13 and sphere<=hi+1e-13
        if z>=2*K*sqrt(D):
            E=2*k*(k+D*K)/(D*z*z)+2*exp(-w*(z/sqrt(D)-K))
            assert abs(sphere-k/(sqrt(D)*z))<=E
print('20 exact-geometry comparisons (two flat slabs and two spheres): PASS')
print('relative finite-z asymptote bound for curved sphere: PASS')
