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
si=2.;se=5.;C0=.7;LL=(.4,1.8)
for H in (.5,1.,2.):
    for w in (0,.17,1.4,6.):
        y,j,X=E(H,si,se,C0,LL,(0,0),1j*w)
        z,k,W=E(H,si,se,4*C0,tuple(l/2 for l in LL),tuple(l/2 for l in LL),1j*w)
        assert abs(y-z)<2e-12 and max(abs(a-b) for a,b in zip(j,k))<2e-12 and abs(W)<2e-12
        if w==0:assert abs(X+C0*(LL[0]-LL[1])*H**2/(2*(H+LL[0])*(H+LL[1])))<1e-12 and abs(X)>1e-5
        aa,_,ww=E(H,si,se,C0,(.2,.2),(.4,.4),1j*w)
        assert abs(aa-(si+se)/(H+.6))<2e-12 and abs(ww)<2e-12
print('12 exact-model complex checks: total and both left currents agree; DC storage differs; silent control passes')
I=F(2);EE=F(5);il=F(1,2);el=F(3);Cap=F(11,7)
d=I-EE;a=el-il;b=I*el-EE*il;q=a+d/2
Hs=[F(1,2),F(1),F(2)]
v=[Cap*((q*h+b)**2+d*d*h*h/12) for h in Hs]
A,B,D=solve([[h*h,h,F(1)] for h in Hs],v)
assert 12*(A-B*B/(4*D))/(d*d)==Cap
assert D/Cap==b*b and B/(2*Cap*b)==q
for h in Hs:
    y,_,_=E(float(h),si,se,float(Cap),(float(il),float(el)),(float(I-il),float(EE-el)),1e-4j)
    exact=Cap*((q*h+b)**2+d*d*h*h/12)*h/((h+I)*(h+EE))**2
    assert abs(y.imag/1e-4-float(exact))<1e-8
print('generic three-slope reconstruction: C=11/7 exactly')
