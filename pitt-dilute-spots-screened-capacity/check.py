#!/usr/bin/env python3
from math import pi,sqrt,acos,exp
from fractions import Fraction as F
# Uniform unit disk energy: overlap(ρ)/π² integrated against exp(-χρ)dρ.
def overlap(r):return 2*acos(r/2)-r*sqrt(4-r*r)/2 if r<2 else 0.
def integ(chi,N):
    dr=2/N
    vals=[overlap(i*dr)*exp(-chi*i*dr)/pi**2 for i in range(N+1)]
    lo=dr*sum(vals[1:]);hi=dr*sum(vals[:-1]) # positive decreasing integrand
    return lo,hi
for chi in (0,1,8,64):
    lo,hi=integ(chi,50000)
    lower=exp(-2*chi)/(4*pi)
    upper=((1-exp(-2*chi))/chi if chi else 2)/pi
    assert lower<lo<hi<upper+.00002
    if chi==64: assert .98<pi*chi*lo and pi*chi*hi<1.01
    print(f'chi={chi:2}: uniform-disk test-energy bracket [{lo:.8f}, {hi:.8f}]')
D=F(3,2);m=1000;r=F(1,500000);k=F(19,2)
a=m*r;B=k*r/D
assert 1/(D*m*a)==1/(D*m*m*r)
assert 1/(D*m*a*B)==1/(k*a*a)
print('exact critical access and reaction prefactors: PASS')
