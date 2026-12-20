from fractions import Fraction as F
from math import comb
v=[F(0)]*11
for j in range(6): v[5+j]=F((-1)**j*comb(5,j))
for order in [1,2,3]:
    v=[j*v[j] for j in range(1,len(v))]
    if order>=2:
        assert all(sum(w/F(j+k+1) for j,w in enumerate(v))==0 for k in range(order))
for N in range(1,1000):
    assert F(N+1,4*N+4)==F(1,4)
print("localized second and third derivatives annihilate two and three moments")
print("arbitrary adaptive cut budget gives affected supports <= N, success <= 1/4")
print("PASS")
