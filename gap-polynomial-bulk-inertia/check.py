#!/usr/bin/env python3
from fractions import Fraction as F
from math import comb
mu=F(5,3); rho=F(7,4); B0=F(1,9); B1=F(1,7)
wallL=(F(1,5),F(2,3),F(3,2))
wallR=(F(2,5),F(3,2),F(8,5))
def moment(H,q,rs=rho):
    dL,uL,pL=wallL;dR,uR,pR=wallR;h=H-dL-dR
    R=B0+B1+dL/uL+h/mu+dR/uR
    layers=((dL,uL,pL),(h,mu,rs),(dR,uR,pR))
    z=R-B0;v=F(0)
    for d,u,p in layers:
        zz=z-d/u
        v+=p*u*(z**(q+1)-zz**(q+1))/(q+1)
        z=zz
    assert z==B1
    return v
def delta(v):
    n=len(v)-1
    return sum((-1)**(n-i)*comb(n,i)*x for i,x in enumerate(v))
gam=F(1,9)
for q in (2,1,0):
    v=[moment(1+i*gam,q) for i in range(q+2)]
    got=delta(v)*mu**q/((gam**(q+1))*__import__('math').factorial(q))
    assert got==rho
    print(f'q={q}: {q+2} distinct gaps recover rho={got}')
# Piecewise-constant rational bumps, an exact interpolation rank witness.
Hs=[F(1),F(3,2),F(2)]
cells=[(F(i,24),F(i+1,24)) for i in (0,2,4)]
v=F(1,100000)
D=wallL[0]+wallR[0]
x=[[((H-a)**3-(H-b)**3)/(3*mu**2) for a,b in cells]+[-v*((H-wallL[0])**3-wallR[0]**3)/(3*mu**2)] for H in Hs]
for k in range(3):
    ik=next(i for i in range(k,3) if x[i][k]); x[k],x[ik]=x[ik],x[k]
    x[k]=[t/x[k][k] for t in x[k]]
    for i in range(3):
        if i!=k:
            x[i]=[a-x[i][k]*b for a,b in zip(x[i],x[k])]
p=[row[-1] for row in x]
assert all(rho+z>0 for z in p)
for H in Hs:
    assert sum(z*((H-a)**3-(H-b)**3)/(3*mu**2) for z,(a,b) in zip(p,cells))+v*((H-wallL[0])**3-wallR[0]**3)/(3*mu**2)==0
print('three-gap diagonal ambiguity with distinct densities and identical DC slopes: PASS')
