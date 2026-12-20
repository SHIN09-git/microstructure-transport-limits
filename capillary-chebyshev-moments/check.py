from fractions import Fraction as F
from math import cos,pi,prod
def test(b,n):
    B=b*b; c=F(B+1,2); d=F(B-1,2); D=b; q=F(b-1,b+1); N=n+1
    z=[F(round(10**7*(float(c)+float(d)*cos(j*pi/N))),10**7) for j in range(N+1)]
    assert z[0]==B and z[-1]==1 and all(x>y for x,y in zip(z,z[1:]))
    w=[1/prod(x-y for j,y in enumerate(z) if i!=j) for i,x in enumerate(z)]
    P=sum(a for a in w if a>0)
    assert sum(w)==0
    w=[a/P for a in w]
    assert all(sum(a*x**k for a,x in zip(w,z))==0 for k in range(n+1))
    gap=abs(sum(a/x**2 for a,x in zip(w,z)))
    alpha=2*(c/D**3+F(N,D**2))*q**N
    tail=2*q**N*((c/D**3+F(N,D**2))/(1-q)+q/(D**2*(1-q)**2))
    assert alpha<gap<2*tail
    print(f'beta={B:2d}, n={n:2d}: alpha < exact gap < 2 tail')
for b in (2,3,4):
    for n in (0,3,7,15):
        test(b,n)
