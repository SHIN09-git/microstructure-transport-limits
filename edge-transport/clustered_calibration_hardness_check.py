#!/usr/bin/env python3
from fractions import Fraction as F
from math import prod
C0=10;cal=(2,4,10);m=len(cal)
a=[F(c-1,c+1)**2 for c in cal]; a0=a[-1]
h=F(1,1000);γ=F(1,50);M=10000;N=10**16
t=[1-2*j*h for j in range(m+2)]; z=[v*v for v in t]
u=[prod(1-y*v for y in a)/prod(v-w for w in z if w!=v) for v in z]
d=[x/y for x,y in zip(u,t)];W=sum(map(abs,d))
assert d[0]>0 and sum(u)==0
assert all(sum(x/(1-y*v) for x,v in zip(u,z))==0 for y in a)
r=[F(i,20) for i in (1,3,5,8)]
fd=lambda c,q:1/(1+(c-1)*q)-1/(1+(c-1)*(1-q))
A=[[1-2*x for x in r]]+[[fd(c,x) for x in r] for c in cal]
B=[v+[F(i==j) for j in range(4)] for i,v in enumerate(A)]
for i in range(4):
  j=next(j for j in range(i,4) if B[j][i])
  B[i],B[j]=B[j],B[i];p=B[i][i];B[i]=[x/p for x in B[i]]
  for k in range(4):
    if k!=i:
      p=B[k][i]; B[k]=[x-p*y for x,y in zip(B[k],B[i])]
invnorm=max(sum(map(abs,row[5:])) for row in B)
assert invnorm<F(11106)
f0=[(j*h if y>0 else 1-j*h,(1-γ)*abs(y)/W) for j,y in enumerate(d)]
assert 1-γ==sum(v for _,v in f0)
new=f0+[(q,γ/(2*(m+1))) for x in r for q in (x,1-x)]
assert len(new)==3*m+4 and sum(v for q,v in new)==1 and sum(q*v for q,v in new)==F(1,2)
assert min(1-q for q,v in new)==h
E=F(4*len(new),N)
dw=invnorm*E
assert γ/(2*(m+1))-dw>F(2,N) and min(v for q,v in f0)>F(2,N)
IDEAL=(1-γ)/W *a0**(m+1)/(1-a0)**(m+2)
Xerr=IDEAL+2*(m+1)*dw+E
Tens=C0*Xerr
assert Tens<F(1,10**6)
Awidth=f0[0][1];target=10**8
Bbound=F(1,target)/h+F(2,M*M)
ratio=Awidth/Bbound
assert ratio>5900
print('fixed calibration',cal,'cluster h',h,'actual layer count',len(new),
      'Brouwer radius',E,'max adjustment',f'{float(dw):.12g}')
print('uniform nominal X difference bound',f'{float(IDEAL):.12g}',
      'actual continuum full-tensor uniform bound',f'{float(Tens):.12g}')
print('at target contrast',target,'pure A region',f'{float(Awidth):.12g}',
      'lower ratio Cartesian x',f'{float(ratio):.12g}')
