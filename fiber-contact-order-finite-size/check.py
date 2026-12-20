import numpy as np
from fractions import Fraction as F
xb=F(3,5); M=F(2)
def Gq(x,p): return x + (1-xb)*(x/xb)**p
for p in range(2,9):
    assert Gq(xb,p)==1
    for x in [F(1,16), F(3,16), F(1,2)]:
        assert (Gq(x,p)-x)/x**p == (1-xb)/xb**p
    e=F(p-1,2*p-1)
    assert 1-e*p/(p-1) == e
print("exact positive arrest-margin coefficient and scaling balance: p=2..8 PASS")
def experiment(p,N,trials=1536):
    rng=np.random.default_rng(20261220+11*N+p)
    b=float(xb); m=float(M); ans=0
    j=np.arange(1,N)/N
    for i in range(0,trials,24):
        B=min(24,trials-i)
        spacing=rng.exponential(size=(B,N+1))
        raw=np.cumsum(spacing,axis=1)
        raw=raw[:,:-1]/raw[:,[-1]]
        lo=np.zeros(B); hi=np.full(B,b)
        for _ in range(50):
            x=(hi+lo)/2
            over=x+(1-b)*(x/b)**p>raw[:,0]
            hi=np.where(over,x,hi);lo=np.where(over,lo,x)
        x=(lo+hi)/2
        cap=np.minimum(b,x[:,None]+(1-x[:,None]/m)*j)
        pmax=cap+(1-b)*(cap/b)**p
        ans+=int(np.count_nonzero(np.all(raw[:,1:]<=pmax,axis=1)))
    return ans
for p in (2,3,4):
    theta=(p-1)/(2*p-1)
    v=[]
    for N in (512,4096,16384):
        k=experiment(p,N)
        v.append(f"{k}/1536 [{N**theta*k/1536:.3f}]")
    print(f"p={p}, theta={F(p-1,2*p-1)}: "+", ".join(v))
print("N=512,4096,16384; bracketed values are N^theta times empirical first-collapse probability.")
