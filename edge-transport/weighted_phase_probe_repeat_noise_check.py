#!/usr/bin/env python3
from fractions import Fraction as F
from math import comb,ceil

def oddceil(a):
    k=ceil(a)
    return k+(1-k%2)

def local(p0,p,j):
    m=oddceil(2*(j+5)/(1-2*p0)**2)
    pm=sum(comb(m,l)*p**l*(1-p)**(m-l) for l in range(m//2+1,m+1))
    d=2*pm*(1-pm)
    assert pm<F(1,2**(j+5)) and d<F(1,2**(j+4))
    ex=1/(1-2*pm)
    assert ex*ex*(1-2*d)==1
    b=[F(comb(2*r,r),2**r) for r in range(7)]
    S7=sum(a*d**r for r,a in enumerate(b))
    assert S7<=ex<=S7+(2*d)**len(b)/(1-2*d)
    obs2=sum(ar*as_*d**max(r,s) for r,ar in enumerate(b) for s,as_ in enumerate(b))
    bound=4*d/(1-2*d)+16*d/(1-4*d)
    assert obs2-1<=bound<=32*d<=64*pm
    cost=m*(1+2/(1-d))
    assert cost<=F(47,15)*m
    return m,pm,float(cost)

p0=F(1,5)
for j in [0,1,3,7]:
    for p in [F(1,10),F(1,5)]:
        m,pm,c=local(p0,p,j)
        print('level',j,'local p',p,'majority repeats',m,
              'wrong after vote',f'{float(pm):.7g}','expected raw reads per sign',f'{c:.7g}')
k=8
budget=2*k*F(47,15)*(15/(1-2*p0)**2+2)
print('uniform expected reads per k=8 moment draw upper',budget,float(budget))
assert budget<2190
