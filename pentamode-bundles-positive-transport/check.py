from itertools import product
from fractions import Fraction as Q
from math import gcd
ds=[p for p in product((-1,1),repeat=3) if p[0]*p[1]*p[2]==1]
assert len(ds)==4
for i in range(3):
    assert sum(x[i] for x in ds)==0
    for j in range(3):
        assert sum(Q(x[i]*x[j],3) for x in ds)==Q(4*(i==j),3)
M=[tuple((x-1)//2 for x in p) for p in ds]
assert sorted(M)==[(-1,-1,0),(-1,0,-1),(0,-1,-1),(0,0,0)]
a,b,c=M[:3]
det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
assert abs(det)==2
# For a trace-free symmetric E use the sum-zero test before any node solve.
E=((Q(2),Q(1,3),Q(2,7)),(Q(1,3),Q(-1),Q(1,5)),(Q(2,7),Q(1,5),Q(-1)))
rhs=[]
for p,m in zip(ds,M):
    rhs.append(-sum(p[i]*E[i][j]*m[j] for i in range(3) for j in range(3)))
assert sum(rhs)==0
sol=tuple(sum(r*p[i] for p,r in zip(ds,rhs))/4 for i in range(3))
assert all(sum(p[i]*sol[i] for i in range(3))==r for p,r in zip(ds,rhs))
axes=[(1,0,0),(0,1,0),(0,0,1)]
def energy(E,vs):
    return sum(Q(sum(E[i][j]*p[i]*p[j] for i in range(3) for j in range(3))**2,sum(x*x for x in p)**2) for p in vs)/len(vs)
diag=((1,0,0),(0,-1,0),(0,0,0))
shear=((0,1,0),(1,0,0),(0,0,0))
assert energy(diag,axes)==Q(2,3) and energy(shear,axes)==0
assert energy(diag,ds)==0 and energy(shear,ds)==Q(4,9)
print('tetrahedral force and conductivity balance exact, initial winding index 2')
print('exact nonaffine vertex translations eliminate the stretch of a representative trace-free load')
print('axis/body auxiliary families give opposite exact cubic anisotropy signatures')
print('PASS rational graph check; fixed-node stress, beam and reach estimates are analytic')
