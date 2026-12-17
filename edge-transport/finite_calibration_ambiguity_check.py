#!/usr/bin/env python3
from fractions import Fraction as F
from math import prod

cal=(2,4,10)
s=[F(1,c-1) for c in cal];t=[F(c,c-1) for c in cal]
h=lambda c,q:1/(1+(c-1)*q)
ell=lambda c,q:1/(1-(1-F(1,c))*q)
Q=lambda q:prod((q+x)*(y-q) for x,y in zip(s,t))
q=[F(0),F(1,1000)]+[F(i,10) for i in (1,2,4,5,6,8,9)]
w=[Q(v)/prod(v-u for u in q if u!=v) for v in q]
W=sum(x for x in w if x>0)
assert sum(w)==0 and sum(a*k for a,k in zip(w,q))==0
assert all(sum(a*f(c,k) for a,k in zip(w,q))==0 for c in cal for f in (h,ell))
Pm=[[max(F(0),sgn*x)/W for x in w] for sgn in [1,-1]]
mean=sum(p*j for p,j in zip(Pm[0],q))
assert 0<mean==sum(p*j for p,j in zip(Pm[1],q))<F(1,2)
th=(F(1,2)-mean)/(1-mean); gamma=F(1,50)
r=[F(i,10) for i in (1,2,3,4,6,7,8,9)]
assert sum(r)/8==F(1,2)
base=[[(q_i,(1-gamma)*(1-th)*p) for q_i,p in zip(q,P) if p]
      +[(F(1),(1-gamma)*th)]+[(q_i,gamma/8) for q_i in r] for P in Pm]
assert [len(B) for B in base]==[14,13]
assert all(sum(v for qi,v in b)==1 and sum(qi*v for qi,v in b)==F(1,2) for b in base)
def avg(B,f,c):
    return sum(v*f(c,qi) for qi,v in B)
for c in cal:
    assert all(avg(base[0],f,c)==avg(base[1],f,c) for f in (h,ell))
    print('nominal common calibration',c,'x',f'{float(avg(base[0],h,c)):.12f}',
          'y inverse',f'{float(avg(base[0],ell,c)):.12f}')

A=[[F(1)]*8,r]+[[f(c,x) for x in r] for c in cal for f in (h,ell)]
B=[row+[F(i==j) for j in range(8)] for i,row in enumerate(A)]
det=F(1)
for i in range(8):
    j=next(j for j in range(i,8) if B[j][i])
    B[i],B[j]=B[j],B[i]
    d=B[i][i]
    det*=d*(1 if j==i else -1)
    B[i]=[b/d for b in B[i]]
    for j in range(8):
        if j!=i:
            a=B[j][i]
            B[j]=[b-a*c for b,c in zip(B[j],B[i])]
assert all(row[:8]==[F(i==j) for j in range(8)] for i,row in enumerate(B))
assert all(sum(A[i][j]*B[j][8+k] for j in range(8))==int(i==k)
           for i in range(8) for k in range(8))
C=max(sum(map(abs,row[10:])) for row in B)
assert C==F(653259560274496,23066015625)<28322
N=10**10;R=14
E=F(4*R*max(cal),N); dw=28322*E
assert gamma/8-dw>F(2,N)
assert min(y for bi in base for _,y in bi)>F(2,N)
assert all(qi>=F(1,1000) for qi,_ in base[1])
q0w=sum(y for qi,y in base[0] if qi==0)
print('basis det',det,'inverse selected row bound',C)
print('calibration self-map radius',E,'width correction upper',dw,'A pure high width',float(q0w))
for c,target in [(10**4,F('10.60')),(10**6,F(964))]:
    A0=avg(base[0],h,c); B0=avg(base[1],h,c)
    A_low=A0-dw*sum(h(c,x) for x in r); B_up=B0+F(4*R,N)
    assert A_low/B_up>target
    print('target contrast',c,'A lower',f'{float(A_low):.12f}','B upper',f'{float(B_up):.12f}',
          'raw ratio lower',f'{float(A_low/B_up):.12f}','>',target)
