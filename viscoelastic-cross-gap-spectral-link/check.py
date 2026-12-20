from fractions import Fraction as F
rr=(F(1),F(4))
a=(F(1,3),F(2)); b=(F(1),F(8,3))
def c(j,s): return 1+sum(k*s/(s+r) for k,r in zip(j,rr))
def d(j,s): return sum(k*r/(s+r)**2 for k,r in zip(j,rr))
def mass(lam):
    s=-lam
    p,q=c(a,s),c(b,s)
    assert p+q==0 and p*q<0
    return -p*q/(lam*(d(a,s)+d(b,s))/2)
m1=mass(F(1,2)); m2=mass(F(2))
assert (m1,m2,m1/m2)==(F(16,189),F(1,54),F(32,7))
print("one contrast atom links exact physical gap masses by ratio 32/7")
