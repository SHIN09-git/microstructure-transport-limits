"""Integer intervals for the three-deck width ratio at phase contrast 2."""
from fractions import Fraction as F
from math import factorial,comb
from functools import lru_cache
D=10**150
N=462; K=14; x0=F(18147,20) # 907.35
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
    a=mul(c(60*ell),pi)
    u1=mul(mul(mul(c(2*ell),pi),mul(c(2*ell),pi)),c(v))
    u0=mul(u1,c(x0))
    assert mag(u0)<4 and mag(u1)<4
    assert mag(mul(a,c(abs(v*x0/900-1)/2)))<F(1,23)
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
    T=[neg(mul(c(F(v,900)),add(mul(c(x0),z),S[j-1] if j else r))) for j,z in enumerate(S)]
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
            assert sum(mag(t)**2 for t in F0[0])<F(77,50)**2
    return [add(X[0],X[3]) for X in F0]
# Frobenius prefix bound, times at most exp(1/23)<=23/22 inside one layer.
G=F(5,3)
assert F(77,50)*F(23,22)<G
L=F(7,10)
assert G*G*F(pi[1],D)*F(6,75)<L # A_x norm integral bound = G²*(pi/15)*(6/5)
Q=F(6,5);u=L*Q
Ev=2*G*u**(K+1)/factorial(K+1)/(1-u)
E2=2*G*L**2*u**(K-1)/factorial(K-1)/(1-u)
def value(p,x):
    t=c(F(x)-x0); ans=r
    for a in reversed(p):ans=add(mul(t,ans),a)
    return F(ans[0],D)-2-Ev,F(ans[1],D)-2+Ev
brackets=[("906.2358","906.2362","908.4703","908.4708"),("907.0770","907.0775","907.6272","907.6278")]
for b,xx in zip((B,B[::-1]),brackets):
    p=series(b)
    bound=2*F(p[2][1],D)+sum(i*(i-1)*mag(p[i])*Q**(i-2) for i in range(3,K+1))+E2
    assert bound < -F(1,100)
    assert all(abs(F(x)-x0)<Q for x in xx)
    for i,x in enumerate(xx):
        lo,hi=value(p,x)
        assert lo>0 if i in (1,2) else hi<0
    print(*xx, "strict signs - + + -, Delta'' < -1/100")
a,b=brackets
low=F(a[2])-F(a[1]);up=F(b[3])-F(b[0])
assert low/up>F(405,100)
print("width ratio in squared frequency >4.05 at c_high/c_low=2")
