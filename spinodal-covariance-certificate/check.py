from fractions import Fraction as Q
from math import prod
a=[Q(2,3),Q(3,4),Q(4,5),Q(5,6)]
V=[Q(2),Q(13,8),Q(5,4),Q(8,7),Q(6,5)]
W=[v+Q(3,7) for v in V]
n=len(a)
def C(i,j):
    return prod(a[j:i])*V[j]
av={i:C(i+1,0)/C(i,0) for i in range(1,n)}
vv={i:C(i+1,i)/av[i] for i in range(1,n)}
assert all(C(i,j)*C(j+1,0)==C(i,0)*C(j+1,j) for i in range(n+1) for j in range(1,i-1))
lo=C(1,0)**2/vv[1]
hi=W[0]
assert lo<hi
for V0 in (lo,hi):
    aa=[C(1,0)/V0]+list(av.values())
    Vs=[V0]+list(vv.values())+[W[n]]
    assert all(Vs[i]<=W[i] for i in range(n+1))
    assert all(Vs[i+1]>=aa[i]**2*Vs[i] for i in range(n))
    assert all(prod(aa[j:i])*Vs[j]==C(i,j) for i in range(1,n+1) for j in range(i))
# Large total diagonals do not repair a negative latent innovation.
P={(1,0):Q(1),(2,0):Q(2),(3,0):Q(2),(2,1):Q(1),(3,1):Q(1),(3,2):Q(1)}
# Offdiagonal quartet condition passes; diagonals 10 are strictly diagonally dominant.
assert P[3,1]*P[2,0]==P[3,0]*P[2,1]
aa1=P[2,0]/P[1,0]; aa2=P[3,0]/P[2,0]
assert P[3,2]/aa2 < aa1**2*(P[2,1]/aa1)
print("exact covariance compatibility, endpoint choices and impossible innovation: PASS")
