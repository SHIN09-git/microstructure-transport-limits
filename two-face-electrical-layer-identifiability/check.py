from cmath import sqrt,cosh,sinh
from itertools import product
from fractions import Fraction as F

def solve(M,v):
    (a,b),(c,d)=M
    x,y=v
    det=a*d-b*c
    return ((d*x-b*y)/det,(a*y-c*x)/det)
def mul(A,B):
    return tuple(tuple(sum(A[i][t]*B[t][j] for t in range(2)) for j in range(2)) for i in range(2))
I=((1,0),(0,1))
def transfer(stack,k,w):
    M=I
    for a,b,eps,h in stack:
        T,N=a+1j*eps*w,b+1j*eps*w
        b0=sqrt(T*N); d=sqrt(T/N)*h
        c,s=cosh(k*d),sinh(k*d)
        B=((c,s/b0),(s*b0,c))
        M=mul(B,M)
    return M
layer=lambda a,b,e,l:(a,b,e,F(l))
ext0=layer(4,2,2,F(1,5)); ext1=layer(5,5,1,F(1,9))
a=layer(8,1,3,F(1,7)); b=layer(1,8,3,F(1,4)); c=layer(8,1,3,F(1,11))
A=(ext0,a,b,c,ext1); B=(ext0,b,a,c,ext1)
assert A!=B and A!=B[::-1]
maxerr=0
for k,w in product((.1,.5,1,2),(0,.1,1,3)):
    U,V=transfer(A,k,w),transfer(B,k,w)
    maxerr=max(maxerr,max(abs(u-v)/max(1,abs(u),abs(v)) for row1,row2 in zip(U,V) for u,v in zip(row1,row2)))
    q=sqrt((8+3j*w)/(1+3j*w))
    x,y=a[-1]+c[-1], b[-1]
    d=q*x+y/q
    if w:
        p0,p1=solve(((q.real,(1/q).real),(q.imag,(1/q).imag)),(d.real,d.imag))
        assert abs(p0-x)<1e-10 and abs(p1-y)<1e-10
assert maxerr<1e-12
print('sixteen two-port modes agree for non-reversed orientation permutations')
print('three positive frequencies: complex optical length separates both orientation totals')
def poly(p,s,e,w): return (p-w*w*e*e,e*w*s)
assert poly(7,14,1,1)==poly(10,7,2,1)
assert all(poly(7,14,1,w)!=poly(10,7,2,w) for w in (2,3,4))
print('one accidental impedance collision, later frequencies split it (exact)')
