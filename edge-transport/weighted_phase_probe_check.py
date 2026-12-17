#!/usr/bin/env python3
"""Exactly rational finite toy checks, plus the continuum laminate algebra.
This is not a corpus or an experiment; finite kernels serve to check the estimator identities.
"""
from fractions import Fraction as F
from itertools import product
from math import prod, comb, ceil

M=12
fs=tuple([1]*9+[-1]*3)
def kernel(r):
    return [F(int(min(h,M-h)<=r),2*r+1)-F(1,M) for h in range(M)]
Ks=list(map(kernel,[4,2,1,0]))
assert all(sum(K)==0 for K in Ks)

def apply(K,u):
    return [sum(K[h]*u[(x+h)%M] for h in range(M)) for x in range(M)]
def m_j(K,n):
    u=fs
    for _ in range(n):
        u=[f*v for f,v in zip(fs,apply(K,u))]
    return sum(f*v for f,v in zip(fs,apply(K,u)))/M
def label_prod(x,hs):
    out=fs[x]
    for h in hs:
        x=(x+h)%M
        out*=fs[x]
    return out
def exact_delta(j,n):
    N=n+1
    dk=[a-b for a,b in zip(Ks[j],Ks[j-1])]
    assert sum(dk)==0
    condmean=F(0); cond2=F(0); cap2=F(0)
    for i in range(N):
        kernels=[Ks[j]]*i+[dk]+[Ks[j-1]]*(N-i-1)
        L1prod=prod(sum(map(abs,k)) for k in kernels)
        cap2+=4*N*L1prod**2
        for hs in product(range(M),repeat=N):
            w=prod(K[h] for K,h in zip(kernels,hs))
            if not w:
                continue
            zero=hs[:i]+(0,)+hs[i+1:]
            a=[label_prod(x,hs)-label_prod(x,zero) for x in range(M)]
            condmean+=F(sum(a),M)*w
            cond2+=F(sum(t*t for t in a),M)*abs(w)*N*L1prod
    return condmean,cond2,cap2

π=[F(1,2),F(1,4),F(1,8),F(1,8)]
m=F(sum(fs),M)
for n in range(3):
    ms=[m_j(K,n) for K in Ks]
    assert ms[-1]==(1-m*m)*(-m)**n
    d0=sum(map(abs,Ks[0]))**(2*(n+1))
    f2=d0/π[0]; cap=d0/π[0]
    mean=ms[0]
    for j in range(1,4):
        incr,v2,vmax=exact_delta(j,n)
        assert incr==ms[j]-ms[j-1] and v2<=vmax
        mean+=incr
        f2+=v2/π[j]
        cap+=vmax/π[j]
    assert mean==ms[-1] and f2>=mean*mean and f2<=cap
    print('finite exact-check moment',n,'final mean',mean,'actual variance',f2-mean*mean,
          'uniform second moment upper',cap)
    if n==0:
        var0=cap

# One physical example for scale. Contrast=5/4, λ=1/9, n=0, θ=|λ|.
# The planning budget is only for the finite label-query model above.
lam=F(1,9)
theta=lam
tau=F(1,10)
relative_var=var0
blk=ceil(8*relative_var/tau**2)
p=F(1,8)
for R in range(1,100,2):
    fail=sum(F(comb(R,j))*p**j*(1-p)**(R-j) for j in range(R//2+1,R+1))
    if fail<F(1,20): break
u_ex=1-m*m # center example uses exact expectation, not a stochastic observation
lo=1+lam*m-lam**2*(u_ex+tau)/(1-theta)
hi=1+lam*m-lam**2*(u_ex-tau)/(1+theta)
harmonic=(1-lam**2)/(1-lam*m)
assert lo<harmonic<hi
print('contrast 5/4 lambda',lam,'uniform planning draws',blk*R,'blocks',R,'block',blk,'failure bound',fail,
      'label budget at most',4*blk*R)
print('normal laminate illustrative interval',float(lo),float(hi),'exact normalized conductivity',harmonic)

for c,q in [(4,F(1,3)),(9,F(1,2)),(16,F(3,5))]:
    x=F(c-1,c+1)
    for n in [0,2,6,12]:
        tf=2*q**(n+1)/(1+q**(2*n+2))
        def Cheb(t,s):
            a,b=F(1),t
            for _ in range(s-1): a,b=b,2*t*b-a
            return a if s==0 else b
        assert tf==1/abs(Cheb(-1/x,n+1))
        print('Chebyshev contrast',c,'order',n+2,'relative defect allowance',f'{float(tf):.8g}')
