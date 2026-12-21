"""Rational certificate of finite transmission A/B at fixed phase contrast two."""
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
    return F0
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

# Incoming and outgoing uniform free medium.  Use the same exterior normalization
# (u,u'/[2pi sqrt(x)]) before computing the Frobenius norm.
lo,hi=F(90648,100),F(90652,100)
T=(c(lo-x0)[0],c(hi-x0)[1])
def val(entries):
    z=r
    for a in reversed(entries):z=add(mul(T,z),a)
    return (F(z[0],D)-Ev,F(z[1],D)+Ev)
def datum(bb):
    F0=series(bb)
    tr=val([add(a[0],a[3]) for a in F0])
    K=[val([a[i] for a in F0]) for i in (1,2)]
    W=val([mul(c(F(1,2)),add(a[0],neg(a[3]))) for a in F0])
    return tr,K,W
ta,ka,wa=datum(B)
tb,kb,wb=datum(B[::-1])

assert F("2.00667")<ta[0]<ta[1]<F("2.00761")
assert F("1.99059")<tb[0]<tb[1]<F("1.99154")
assert F(1)<lo/900<hi/900<F("1.004")**2
def amp(a):return max(map(abs,a))
# Similarity to free medium normalization.
assert F("1.004")*amp(kb[0])<F(".092")
assert amp(kb[1])<F(".113")
assert amp(wb)<F(".03")
# Allow independent per-cell template replacements of volume discrepancy <=1e-8,
# each repeated regularly thereafter. Froc free propagators at x stay bounded:
# x difference from x0 <= .87; exponent < .7*.87 < .63.
def exp_upper_small(q):
    return 1+q+q*q/(2*(1-q/3))
assert exp_upper_small(F(".63"))<2
assert F(10,3)*F("1.004")<F("3.35")
assert (2*F(pi[1],D))**2*hi<191**2
p=191*F("3.35")**2*F("0.00000001")
assert F("3.35")*p/(1-p)<F(".00008")
# This transfer error gives 2*.00008 trace error, and each entry/diagonal spread
# changes by at most .00008 in exterior normalization.
assert ta[0]-F(".00016")>F("2.00650")
assert tb[0]-F(".00016")>F("1.99040")
assert tb[1]+F(".00016")<F("1.99170")
q=F(".08")
upper2cosh=2+q*q+2*(q**4/24)/(1-q*q/30)
assert upper2cosh<F("2.00650")
assert sum(F(16)**j/factorial(j) for j in range(41))>8*10**6
D2=2*F(".031")**2+F(".093")**2+F(".114")**2
ds=1-(F("1.99170")/2)**2
assert D2/ds<3
print("uniform x in [906.48,906.52]: nominal traces A>(2.00667), 1.99059<B<1.99154")
print("after independent per-period volume changes <=1e-8, A transmits <5e-7 at every integer N>=100")
print("after the same allowed changes, B transmits >.8 at every integer N")
