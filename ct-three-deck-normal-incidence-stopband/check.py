"""Integer fixed-point enclosure of a split periodic normal-incidence stop band."""
from functools import lru_cache
from fractions import Fraction as F
from math import factorial,isqrt
D=10**32
M=462; J=60000; n=33

def ab(d,j):
    a=sum((-1)**i*F(1,(2*i+1)*d**(2*i+1)) for i in range(j))
    b=a+(-1)**j*F(1,(2*j+1)*d**(2*j+1))
    return min(a,b),max(a,b)
a,b=ab(5,30);c,d=ab(239,12)
lo,hi=16*a-4*d,16*b-4*c
pi0=int(D*lo)
assert F(pi0,D)<lo<hi<F(pi0+1,D)
assert 32*4**62*D < factorial(62)  # strong uniform Taylor tail bound at |x|<4

@lru_cache(None)
def rr(s,t):
    k=(s+t//2)%t-t//2
    x=(2*pi0*k)//t
    y=0;z=0
    for i in range(31):
        z+=((-1)**i*x**(2*i)//(D**(max(2*i-1,0))*factorial(2*i))) if i else D
        y+=(-1)**i*x**(2*i+1)//(D**(2*i)*factorial(2*i+1))
    return z,y

def cis(k,t):
    return rr(k%t,t)

def mul(x,y):
    a,b=x;c,d=y
    return ((a*c-b*d)//D,(a*d+b*c)//D)
def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

A=(1,1,-1)
B=(-1,1,1,1,1,-1,1)
C=(1,-1,-1,-1,-1,-1,-1,-1,1,-1,1)
def mask(b):
    t=[z*a for z in b for a in A]
    return [i for i,z in enumerate(t+[-x for x in t]) if z==1]
rows=[mask(B),mask(B[::-1]),mask(C)]

@lru_cache(None)
def fsmall(r,k):
    N=(42,42,66)[r]
    ans=(0,0)
    for j in rows[r]:
        ans=add(ans,cis(-k*j,N))
    return ans

@lru_cache(None)
def center(r,k):
    a,b=(0,0)
    if k%11==0:
        a,b=(11*v for v in fsmall(r,(k//11)%42))
    if k%7==0:
        z,w=mul(cis(-k,2*M),tuple(7*v for v in fsmall(2,(k//7)%66)))
        a+=z;b+=w
    return a,b

def f(r,k):
    a,b=center(r,k%(2*M))
    # One strip centered on zero with width 1/(5M).
    q=D//(5*M) if k==0 else cis(k,10*M)[1]*D//(pi0*k)
    return ((a*q)//D,(b*q)//D)

def raw(r):
    total=(0,0)
    for m in range(-J,J+1):
        if abs(m)==n:continue
        l,h=n-m,n+m
        if (l%7 and l%11) or (h%7 and h%11):continue
        t=mul(f(r,l),f(r,h))
        total=add(total,tuple(v//(n*n-m*m) for v in t))
    return total

# For >J: |k|>=m/2, |n^2-m^2|>3m^2/4, and each mode
# has |hat V(k)| <= 462/(pi|k|). Sum two tails using integral m^-4.
tail=F(32*154**2,9*J**3)
# All trig coordinates err <40/D: <31 floors, <2 input,
# <1 tail. After summing <=462 centers, allow <1e5/D per
# center coordinate, <1e6/D per mode after exact width multiplication,
# <1e7/D in each summand; dividing by integer never increases this.
rounding=F((2*J+1)*10**7,D)
def modulus_bounds(r):
    a,b=raw(r);u=isqrt(a*a+b*b)
    R=2*(tail+rounding) # Euclidean error bound from two coordinate bounds
    return F(u,D)-R, F(u+1,D)+R
a,b=modulus_bounds(0)
c,d=modulus_bounds(1)
assert F(1665,10**9)<a<b<F(1668,10**9)
assert F(407,10**9)<c<d<F(409,10**9)
assert a>4*d
g=min(abs(m*m-n*n) for m in range(-2*n,2*n+1) if abs(m)!=n)
assert g==65
x0=n*n
E=F(2*x0*x0,g)+F(4*x0**3,g*g)
eta=F(1,10**9)
assert 2*eta*x0 < F(g,2)
assert x0*x0*c>E*eta
assert x0*x0*(a-4*d)>5*E*eta
print("periodic n=33: |S_A| in (1665,1668)e-9 and |S_B| in (407,409)e-9")
print("strict actual normal-incidence squared-frequency gap ratio > 4 at 0 < eta <= 1e-9")
