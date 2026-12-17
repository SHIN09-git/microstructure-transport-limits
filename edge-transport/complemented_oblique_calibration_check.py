#!/usr/bin/env python3
from fractions import Fraction as F
from math import prod

cal=(2,4,10);a=[F(c-1,c+1)**2 for c in cal]
q=[F(0),F(1,1000),F(1,10),F(1,4),F(2,5)]
tt=[1-2*v for v in q]; zz=[v*v for v in tt]
Q=lambda x:prod(1-v*x for v in a)
u=[Q(x)/prod(x-y for y in zz if y!=x) for x in zz]
d=[x/v for x,v in zip(u,tt)]; S=sum(map(abs,d)); d=[v/S for v in d]
h=lambda c,q:1/(1+(c-1)*q)
fd=lambda c,q:h(c,q)-h(c,1-q)
assert sum(d_i*t for d_i,t in zip(d,tt))==0
assert all(sum(d_i*fd(c,x) for d_i,x in zip(d,q))==0 for c in cal)
old=[(x if v>0 else 1-x,abs(v)) for x,v in zip(q,d)]
assert d[0]>0 and min(1-x for x,_ in old)==F(1,1000)
r=[F(i,20) for i in (1,3,5,8)]
γ=F(1,50)
base=[(x,(1-γ)*v) for x,v in old]+[(s,γ/8) for x in r for s in (x,1-x)]
assert sum(v for _,v in base)==1 and sum(x*v for x,v in base)==F(1,2)
A=[[1-2*x for x in r]]+[[fd(c,x) for x in r] for c in cal]
B=[row+[F(i==j) for j in range(4)] for i,row in enumerate(A)]
for i in range(4):
    j=next(j for j in range(i,4) if B[j][i])
    B[i],B[j]=B[j],B[i]
    z=B[i][i]; B[i]=[v/z for v in B[i]]
    for j in range(4):
        if j!=i:
            a=B[j][i]; B[j]=[v-a*w for v,w in zip(B[j],B[i])]
assert all(sum(A[i][j]*B[j][4+k] for j in range(4))==int(i==k) for i in range(4) for k in range(4))
C=max(sum(map(abs,b[5:])) for b in B)
assert C==F(23362722403072,2103620625)<11106
M=10000; X=(M,1,1);Y=(0,1,-1)
det=lambda i,j:X[i]*Y[j]-Y[i]*X[j]
assert sum(x*y for x,y in zip(X,Y))==0 and (det(1,2),det(0,2),det(0,1))==(-2,-M,M)
assert sum(y*y for y in Y)<sum(x*x for x in X)
print('coordinate-plane covering determinants',det(1,2),det(0,2),det(0,1))
N=10**10;R=len(base);E=F(4*R,N); dw=11106*E
assert dw+F(2,N)<γ/8 and min(v for x,v in base)>F(2,N)
print('unretuned A pure high width',f'{float(base[0][1]):.12f}',
      'self-map radius',E,'max width adjustment',dw,'inverse bound',C)
for c in cal:
    A0=sum(w*h(c,q) for q,w in base); B0=sum(w*h(c,1-q) for q,w in base)
    assert A0==B0
    print('nominal matched X',c,f'{float(A0):.12f}')
for c,target in [(10**4,F('10.61')),(10**6,F('965.69'))]:
    A0=sum(w*h(c,q) for q,w in base); B0=sum(w*h(c,1-q) for q,w in base)
    e=dw*sum(fd(c,x) for x in r)
    Xratio=(A0-e)/(B0+e+E)
    car=(A0-e)/(B0+e+E+F(2,M**2))
    assert Xratio>car>target
    print('contrast',c,'X ratio lower',f'{float(Xratio):.12f}',
          'Cartesian x ratio lower',f'{float(car):.12f}','>', target)
