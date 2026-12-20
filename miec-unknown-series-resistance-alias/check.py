#!/usr/bin/env python3
from fractions import Fraction as F
from cmath import sqrt,sinh,cosh
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def solve(M,b):
    M=[list(x)+[y] for x,y in zip(M,b)];n=len(b)
    for i in range(n):
        k=max(range(i,n),key=lambda j:abs(M[j][i]));M[i],M[k]=M[k],M[i]
        M[i]=[x/M[i][i] for x in M[i]]
        for j in range(n):
            if j!=i:M[j]=[a-M[j][i]*bb for a,bb in zip(M[j],M[i])]
    return [r[-1] for r in M]
def E(H,si,se,C,LL,RR,s):
    k=sqrt(s*C*(1/si+1/se));W=[se/(si+se),-si/(si+se)]
    def basis(x,f):
        if k==0:return (1,x/H,f,f*(x/H-.5)),(0,1/H,0,f/H)
        y=k*(x-H/2)
        return (1,x/H,f*cosh(y),f*sinh(y)),(0,1/H,f*k*sinh(y),f*k*cosh(y))
    M=[]
    for j in (0,1):
        a,b=basis(0,W[j]);M.append(tuple(x-LL[j]*y for x,y in zip(a,b)))
    for j in (0,1):
        a,b=basis(H,W[j]);M.append(tuple(x+RR[j]*y for x,y in zip(a,b)))
    q=solve(M,[1,1,0,0]); jl=[-sig*dot(basis(0,W[j])[1],q) for j,sig in enumerate((si,se))]
    return sum(jl),jl,C*q[2]*(2*sinh(k*H/2)/k if k else H)

S=rho=F(1); l=F(3,5); r=F(7,10); bL=F(1,10); bR=F(3,20); star=F(1,10)
def par(f, sk):
    K=S*f*(1-f); assert sk*sk==K
    d=bR-bL;D=S*d/sk; a=S*bL/sk
    I=l+r+f*D;EE=l+r-(1-f)*D
    il=l-f*a;el=l+(1-f)*a
    left=(il,el);right=(I-il,EE-el);rs=star-(2*f-1)*D/S
    assert all(p>0 for p in left+right+(rs,))
    assert (1-f)*left[0]+f*left[1]==l and (1-f)*right[0]+f*right[1]==r
    assert (left[1]-left[0])*sk/S==bL and (right[0]-right[1])*sk/S==bR
    for H in (F(1,2),F(1),F(3,2)):
        dc=f/(H+I)+(1-f)/(H+EE)
        assert 1/dc+rs==H+l+r+star-d*d/(H+l+r)
    return [f,1-f,rho*K,left,right,rs]
p=par(F(1,2),F(1,2));q=par(F(1,5),F(2,5))
for H in (.4,1.,2.5):
    for w in (.03,.1,1.2,3,25):
        y,_,_=E(H,*map(float,p[:3]),tuple(map(float,p[3])),tuple(map(float,p[4])),1j*w)
        z,_,_=E(H,*map(float,q[:3]),tuple(map(float,q[3])),tuple(map(float,q[4])),1j*w)
        assert abs(1/y+p[-1]-1/z-q[-1])<1e-12
        assert abs(1/y-1/z-F(3,40))<1e-12
print('15 complex boundary solves: measured spectra coincide exactly at displayed precision')
print('all four contacts strictly positive; C=1/4 vs 4/25, Rs=1/10 vs 7/40')
print('removing series resistances gives constant intrinsic offset 3/40: PASS')
