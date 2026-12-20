from math import cos,sin,pi,sqrt
vs=[(sqrt(2/3)*cos(2*pi*j/5),sqrt(2/3)*sin(2*pi*j/5),1/sqrt(3)) for j in range(5)]
rows=[]
for x,y,z in vs:
    assert abs(x*x+y*y-2*z*z)<1e-14
    rows.append([1/sqrt(3),sqrt(2)*x*z,sqrt(2)*y*z,(x*x-y*y)/sqrt(2),sqrt(2)*x*y])
want=[5/3,10/9,10/9,5/9,5/9]
for i in range(5):
    for j in range(5):
        assert abs(sum(r[i]*r[j] for r in rows)-(want[i] if i==j else 0))<1e-14
from fractions import Fraction as Q
n=[Q(1),Q(2),Q(3)]
X=[[0,-n[2],n[1]],[n[2],0,-n[0]],[-n[1],n[0],0]]
B=[[sum(X[i][k]*X[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
assert B==[[13,-2,-3],[-2,10,-6],[-3,-6,5]]
assert all(sum(row[k]*n[k] for k in range(3))==0 for row in B)
print('five-azimuth readout frame and divergence-free double-curl symbol: PASS')
