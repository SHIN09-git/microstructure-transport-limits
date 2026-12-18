"""Exact profile moment and equal-cut scaling checks (polynomial witness)."""
from fractions import Fraction as F
from math import comb
psi=[(-1)**k*comb(3,k) for k in range(4)]  # (1-u²)^3 on [-1,1]
def moment(power):
    c=[1]
    for _ in range(power):
        n=[0]*(len(c)+len(psi)-1)
        for i,a in enumerate(c):
            for j,b in enumerate(psi):
                n[i+j]+=a*b
        c=n
    return sum(F(2*v,2*k+1) for k,v in enumerate(c))
L,R0,rc=F(4),F(1,2),F(1,4)
scale,width,t=F(1,128),F(1,8),F(1,13)
add1=2*width*t*moment(1)
add2=2*width*(2*R0*t*moment(1)+t*t*moment(2))
for where in (F(1,3),F(2,3)):
    assert width<where and where+width<1
    print(where,"common first moment increment",add1,"second",add2)
print("common x area divided by pi",(scale*R0)**2,(scale*rc)**2)
print("common transverse low cut decrement",2*scale**2*add1)
