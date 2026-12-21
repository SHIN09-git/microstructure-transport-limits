"""Check the first discriminant coefficient not fixed by three-point words."""
from fractions import Fraction as F
from math import factorial,comb
from functools import lru_cache
D=10**150
N=462; K=4; x0=F(1089)
B=(-1,1,1,1,1,-1,1)
C=(1,-1,-1,-1,-1,-1,-1,-1,1,-1,1)
A=(1,1,-1)

def c(z):
    z=F(z)*D
    return (z.numerator//z.denominator,-(-z.numerator//z.denominator))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[1],-a[0])
def mul(a,b):
    t=[x*y for x in a for y in b]
    return min(t)//D,-(-max(t)//D)
def mag(a):return F(max(abs(a[0]),abs(a[1])),D)
def at(t,j):
    p=sum((-1)**i*F(1,(2*i+1)*t**(2*i+1)) for i in range(j))
    q=p+(-1)**j*F(1,(2*j+1)*t**(2*j+1))
    return min(p,q),max(p,q)
a,b=at(5,115);u,v=at(239,38)
pi=(c(16*a-4*v)[0],c(16*b-4*u)[1])
assert pi[1]-pi[0]<4
r=(0,0);one=c(1)
@lru_cache(None)
def lmat(ell,v):
    a=mul(c(66*ell),pi)
    u0=mul(a,a)
    u1=u0 if v==2 else r
    assert mag(u0)<4 and mag(u1)<4
    U=[one]
    for i in range(90):U.append(mul(U[-1],u0))
    J=[one]
    for i in range(K):J.append(mul(J[-1],u1))
    cs=[];ss=[]
    for j in range(K+1):
        x=y=r
        for k in range(j,91):
            zz=mul(c((-1)**k*comb(k,j)*F(1,factorial(2*k))),U[k-j])
            w=mul(c((-1)**k*comb(k,j)*F(1,factorial(2*k+1))),U[k-j])
            x=add(x,zz);y=add(y,w)
        def tails(t):
            return (t[0]-1,t[1]+1)
        cs.append(tails(mul(J[j],x)))
        ss.append(tails(mul(J[j],y)))
    S=[mul(a,z) for z in ss]
    T=[neg(add(z,S[j-1] if j and v==2 else r)) for j,z in enumerate(S)]
    return list(zip(cs,S,T,cs))
assert F(2*8**91,factorial(182))<F(1,D)

def mm(a,b):
    x,y,z,w=a;p,q,r,s=b
    return (add(mul(x,p),mul(y,r)),add(mul(x,q),mul(y,s)),add(mul(z,p),mul(w,r)),add(mul(z,q),mul(w,s)))
def madd(a,b):return tuple(add(x,y) for x,y in zip(a,b))
M0=(r,r,r,r)
def append(L,R):
    out=[]
    for i in range(K+1):
        o=M0
        for j in range(i+1):o=madd(o,mm(L[j],R[i-j]))
        out.append(o)
    return out
def mask(b):
    tmp=[v*w for v in b for w in A]
    return [z==1 for z in tmp+[-x for x in tmp]]
def series(b):
    P=mask(b);Q=mask(C)
    seq=[j for j in range(2*N) if (P[(j//2)%42] if j%2==0 else Q[(j//2)%66])]
    assert len(seq)==N
    eps=F(1,5*N)
    F0=[(one,r,r,one)]+[M0]*K
    for a,z in zip(seq,seq[1:]+[seq[0]+2*N]):
        for ell,v in ((eps,2),(F(z-a,2*N)-eps,1)):
            F0=append(lmat(ell,v),F0)
    return [add(X[0],X[3]) for X in F0]
aa,bb=series(B),series(B[::-1])
gap=[add(a,neg(b)) for a,b in zip(aa,bb)]
assert all(a<=0<=b for a,b in gap[:4])
assert all(mag(a)<F(1,10**20) for a in gap[:4])
assert F(33,1000)<F(gap[4][0],D)<F(gap[4][1],D)<F(34,1000)
pl,pu=[F(p,D) for p in pi]
lower=pl*pl*x0**3*(F(1665,10**9)**2-F(409,10**9)**2)
upper=pu*pu*x0**3*(F(1668,10**9)**2-F(407,10**9)**2)
assert lower<F(gap[4][0],D)<F(gap[4][1],D)<upper
print("fixed x=33^2: transfer differences enclose zero through degree 3")
print("degree 4 transfer coefficient (A-B) is strictly between .033 and .034")
print("transfer coefficient agrees with the independent second-order open-gap formula enclosure")
