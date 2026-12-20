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

def inv(S,ell,f,a,il,C):
    K=S*f*(1-f)
    return S,ell,il+f*a,K*a*a/S**2,C/K
S=ell=F(1)
data=[(F(1,2),F(2,5),F(3,10),F(1,4)),(F(1,5),F(1,2),F(2,5),F(4,25))]
J=inv(S,ell,*data[0])
assert J==inv(S,ell,*data[1])==(F(1),F(1),F(1,2),F(1,25),F(1))
aF,bF=J[3]/(J[3]+(ell-J[2])**2),J[2]**2/(J[2]**2+J[3])
assert aF==F(4,29) and bF==F(25,29) and aF<data[1][0]<data[0][0]<bF
def zred(H,s,S,ell,l,D,rho):
    kk=sqrt(s*rho);Eexp=__import__('cmath').exp(-kk*H)
    AA,BB=solve([[1+l*kk,(1-l*kk)*Eexp],
                [(1-(ell-l)*kk)*Eexp,1+(ell-l)*kk]],[1,1])
    w0=AA+BB*Eexp;wH=AA*Eexp+BB
    return (H+ell)/S+D*((w0-1)/l+(wH-1)/(ell-l))
for H in (.2,.5,1,3):
    for w in (.12,1.5,5,40):
        zz=[];stores=[]
        for f,a,il,C in data:
            el=il+a
            assert 0<il<ell and 0<el<ell
            res,_,Q=E(H,float(f),float(1-f),float(C),(float(il),float(el)),(float(ell-il),float(ell-el)),1j*w)
            zz.append(1/res);stores.append(Q)
        assert abs(zz[0]-zz[1])<1e-12
        assert abs(zz[0]-zred(H,1j*w,*map(float,J)))<1e-12
        assert abs(stores[0]-stores[1])>1e-5
S,ell,l,D,rho=J
p=l*(ell-l)
A=D*ell/p; L=rho*D; B2=D*D*(ell*ell-2*p)**2/(p**4*rho)
assert B2*L*ell**3/A**3==(ell*ell-2*p)**2/p
print('16 complex full-model / reduced-form checks: all four contacts positive, exact alias')
print('chemical capacities 1/4 vs 4/25, feasible conductivity fraction [4/29,25/29]')
print('recovered invariant polynomial identity: PASS')
